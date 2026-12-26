"""任务 19。相同细胞、相同参数，依次计算各空间的投票、聚类和邻域构成。"""
import argparse
import gc
import hashlib
import json
from importlib.metadata import version
from time import perf_counter

import anndata as ad
import h5py
import leidenalg as la
import numpy as np
import pandas as pd
import scanpy as sc
import torch
from scipy import sparse
from sklearn.metrics import adjusted_rand_score, confusion_matrix

from batch_diagnostics import local_fractions
from task19_prepare import LOCAL, ROOT, SOURCE, TABLE, N, LIMIT, read_obs, sample_rows, save_json
from task19_vote import neighbors, vote, K

SPACES = ("Harmony", "Geneformer", "PCA")
BATCH_FILE = ROOT / "data/processed/adata_pca_batch_pc030.h5ad"
NK, T = "NK cells", "T lymphocytes"


def read_data(name):
    with np.load(LOCAL / "embedding.npz") as e:
        rows = e["rows"]
        if name == "Geneformer":
            x = e["vectors"]
    with h5py.File(SOURCE) as f, np.load(LOCAL / "rows.npz") as meta:
        obs = read_obs(f)
        np.testing.assert_array_equal(obs.index, meta["names"])
        assert len(rows) in (N, 20000)
        np.testing.assert_array_equal(rows, sample_rows(obs, len(rows)))
        obs = obs.iloc[rows].copy()
        obs["raw_length"] = meta["raw_lengths"][rows]
        assert obs.Sample.nunique() == 26 and obs.Cell_type.nunique() == 8
        if name != "Geneformer":
            key = "X_pca_harmony" if name == "Harmony" else "X_pca"
            x = f["obsm/"+key][:, :30][rows]
    assert x.shape == (len(rows), 256 if name == "Geneformer" else 30)
    assert np.isfinite(x).all() and (np.std(x, axis=0) > 0).all()
    print(name, x.shape, "作者 NK", obs.Cell_type.eq(NK).sum(), "样本数", obs.Sample.nunique())
    return obs, np.ascontiguousarray(x)


def graph_and_umap(obj, name):
    # 只有全量基线可复用原图。子集不能直接切全图，需在同一批细胞上重建邻居。
    if len(obj) == N and name != "Geneformer":
        tag = "harmony" if name == "Harmony" else "uncorrected"
        with h5py.File(BATCH_FILE) as f, h5py.File(SOURCE) as src:
            np.testing.assert_array_equal(ad.io.read_elem(f["obs"]).index, obj.obs_names)
            key = "neighbors_"+tag
            p = ad.io.read_elem(f["uns/"+key])["params"]
            assert (p["n_neighbors"], p["n_pcs"], p["random_state"], p["metric"]) == (15, 30, 0, "euclidean")
            np.testing.assert_array_equal(f["obsm/"+p["use_rep"]][:, :30], obj.obsm["rep"])
            for part in ("distances", "connectivities"):
                obj.obsp[part] = ad.io.read_elem(f["obsp/"+key+"_"+part]).tocsr()
            if name == "Harmony":
                assert (obj.obsp["connectivities"] != ad.io.read_elem(src["obsp/connectivities"])).nnz == 0
            obj.obsm["X_umap"] = f["obsm/X_umap_"+tag][()]
    else:
        sc.pp.neighbors(obj, n_neighbors=15, use_rep="rep", n_pcs=obj.obsm["rep"].shape[1],
                        metric="euclidean", method="umap", random_state=0)
        print(name, "构图完成，开始 UMAP")
        sc.tl.umap(obj, min_dist=0.5, spread=1., maxiter=200, random_state=0)
    g = obj.obsp["connectivities"].tocsr()
    xy = obj.obsm["X_umap"]
    assert np.isfinite(xy).all() and xy.shape == (len(obj), 2)
    assert g.nnz > 0 and np.isfinite(g.data).all() and (g.data >= 0).all()
    assert abs(g-g.T).max() < 1e-6
    return g, xy


def recall_graph(dist, nearest):
    # Scanpy 的 15 个位置包含自身。抽取有向非自身边，与精确前 14 位比对。
    n = len(nearest)
    d = dist.copy().tocsr()
    d.setdiag(0)
    d.eliminate_zeros()
    ref = sparse.csr_matrix((np.ones(14*n, np.int8), (np.repeat(np.arange(n), 14),
                            nearest[:, :14].ravel())), shape=d.shape)
    # Scanpy 版本在 n_neighbors=15 时可能保留 14 或 15 条非自环边。
    assert d.nnz <= 15*n and d.nnz > 13*n
    return 100*d.multiply(ref).count_nonzero()/(14*n)


def partition(g, obs):
    tmp = ad.AnnData(obs=pd.DataFrame(index=obs.index))
    sc.tl.leiden(tmp, resolution=0.8, random_state=0, key_added="part", adjacency=g,
                 flavor="leidenalg", directed=False, use_weights=True, n_iterations=-1,
                 partition_type=la.RBConfigurationVertexPartition)
    return tmp.obs.part.to_numpy(int)


def graph_metrics(obj, g, labels):
    obs = obj.obs
    obj.uns["neighbors_19"] = {"connectivities_key": "connectivities"}
    m = local_fractions(obj, "19")
    nk = obs.Cell_type.eq(NK).to_numpy()
    tc = obs.Cell_type.eq(T).to_numpy()
    # 直接计算 NK 指向 T 的权重，避免把所有异型邻居都解释成 T。
    a = g.astype(np.float64)
    a.setdiag(0)
    a.eliminate_zeros()
    strength = np.asarray(a.sum(axis=1)).ravel()
    nk_to_t = (a @ tc)[nk]/strength[nk]
    np.testing.assert_allclose((a @ nk)[nk]/strength[nk]*100, m.same_type_pct[nk], atol=1e-8)
    assert (nk_to_t*100+m.same_type_pct[nk] <= 100+1e-6).all()
    return dict(n_clusters=len(np.unique(labels)), ari_vs_author=adjusted_rand_score(obs.Cell_type, labels),
                ari_vs_final=adjusted_rand_score(obs.leiden, labels),
                same_sample_pct=m.same_sample_pct.mean(), same_type_pct=m.same_type_pct.mean(),
                nk_same_type_pct=m.same_type_pct[nk].mean(), nk_to_t_pct=100*nk_to_t.mean(),
                nk_same_sample_pct=m.same_sample_pct[nk].mean())


def get_votes(obj, name, resume):
    path = LOCAL / f"{name}_knn.npz"
    x = obj.obsm["rep"]
    samples = pd.factorize(obj.obs.Sample)[0]
    if not (resume and path.is_file()):
        ids = neighbors(x, samples)
        tmp = path.with_suffix(".tmp.npz")
        np.savez(tmp, ids=ids, x=x, samples=samples)
        tmp.replace(path)
    with np.load(path) as d:
        np.testing.assert_array_equal(d["x"], x)
        np.testing.assert_array_equal(d["samples"], samples)
        ids = d["ids"]
    assert ids.shape == (2, len(obj), K) and (ids[0] != np.arange(len(obj))[:, None]).all()
    assert (samples[ids[1]] != samples[:, None]).all()
    codes, labs = pd.factorize(obj.obs.Cell_type, sort=True)
    (pred, ties), (cross, cross_ties) = [vote(idx, codes) for idx in ids]
    metrics = dict(knn_accuracy_pct=100*np.mean(pred == codes), cross_sample_accuracy_pct=100*np.mean(cross == codes),
                   ties=ties, cross_sample_ties=cross_ties)
    print(name, "投票", metrics)
    per_type = []
    for k, label in enumerate(labs):
        mask = codes == k
        lengths = obj.obs.raw_length.to_numpy()[mask]
        per_type.append(dict(space=name, author_type=label, n_cells=int(mask.sum()),
                             recall_pct=100*(pred[mask] == k).mean(),
                             cross_sample_recall_pct=100*(cross[mask] == k).mean(),
                             median_mapped_genes=np.median(lengths), truncated_pct=100*(lengths > LIMIT).mean()))
    assert np.trace(confusion_matrix(codes, pred)) == (pred == codes).sum()
    return ids[0], metrics, per_type


def compare(name, resume):
    start = perf_counter()
    obs, x = read_data(name)
    obj = ad.AnnData(obs=obs, obsm={"rep": x})
    nearest, votes, classes = get_votes(obj, name, resume)
    gc.collect()
    g, xy = graph_and_umap(obj, name)
    recall = recall_graph(obj.obsp["distances"], nearest)
    print(name, "Scanpy 有向邻居召回率", recall, "开始 Leiden")
    labels = partition(g, obs)
    summary = graph_metrics(obj, g, labels)
    if len(obs) == N and name in ("Harmony", "PCA"):
        source = pd.read_csv(TABLE / "16b_benchmark.csv").set_index("setting")
        ref = source.loc["baseline" if name == "Harmony" else "raw"]
        for key in ("same_type_pct", "same_sample_pct", "nk_same_type_pct", "ari_vs_final", "n_clusters"):
            np.testing.assert_allclose(summary[key], ref[key], rtol=0, atol=6e-7)
        print(name, "已重现任务 16B 的邻域、簇数与相对定版 ARI")
    row = dict(space=name, n_cells=len(obs), n_nk=int(obs.Cell_type.eq(NK).sum()), dimensions=x.shape[1],
               **votes, **summary, graph_neighbor_recall_pct=recall, graph_edges=int(g.nnz))
    print(row, "耗时", round(perf_counter()-start, 2))
    # 每个空间单独落盘，保存坐标和分区用于本地复核，不将细胞级对象写入公开目录。
    path = LOCAL / f"{name}_graph.npz"
    temp = path.with_suffix(".tmp.npz")
    sparse.save_npz(temp, g)
    temp.replace(path)
    path = LOCAL / f"{name}_result.npz"
    temp = path.with_suffix(".tmp.npz")
    np.savez(temp, names=obs.index.to_numpy(str), xy=xy, labels=labels, x=x,
             summary=json.dumps(row), classes=json.dumps(classes))
    temp.replace(path)


def cluster3_rows(name, obs):
    # 固定起点为定版簇 3 的 NK 或 T，候选邻居仍是全图，不在该簇内重新构图。
    original = obs.leiden.to_numpy(int) == 3
    assert original.sum() == 10043
    codes, _ = pd.factorize(obs.Cell_type, sort=True)
    nk = obs.Cell_type.eq(NK).to_numpy()
    tc = obs.Cell_type.eq(T).to_numpy()
    sample = pd.factorize(obs.Sample)[0]
    g = sparse.load_npz(LOCAL / f"{name}_graph.npz").astype(float)
    g.setdiag(0)
    g.eliminate_zeros()
    with np.load(LOCAL / f"{name}_knn.npz") as data:
        ids = data["ids"]
        np.testing.assert_array_equal(data["samples"], sample)
    for label, mask, n in [(NK, nk, 7762), (T, tc, 2280)]:
        group = original & mask
        assert group.sum() == n
        a = g[group].tocsr()
        strength = np.asarray(a.sum(axis=1)).ravel()
        assert (strength > 0).all()
        # 两种投票只筛选查询行。候选列与作者大类编码仍对应全部细胞。
        pred, cross = [vote(idx[group], codes)[0] for idx in ids]
        assert (sample[ids[1, group]] != sample[group, None]).all()
        yield dict(space=name, source_author_type=label, n_cells=n,
                   cross_sample_recall_pct=100*(cross == codes[group]).mean(),
                   recall_pct=100*(pred == codes[group]).mean(),
                   to_nk_pct=100*np.mean((a @ nk)/strength),
                   to_t_pct=100*np.mean((a @ tc)/strength),
                   same_sample_pct=100*np.mean((a @ np.eye(26)[sample])[np.arange(n), sample[group]]/strength))


def publish_tables():
    summaries, per_class, partitions, boundary = [], [], {}, []
    for name in SPACES:
        obs, x = read_data(name)
        with np.load(LOCAL / f"{name}_result.npz") as d:
            np.testing.assert_array_equal(d["names"], obs.index)
            np.testing.assert_array_equal(d["x"], x)
            partitions[name] = d["labels"]
            summaries.append(json.loads(d["summary"].item()))
            per_class.extend(json.loads(d["classes"].item()))
        if len(obs) == N:
            boundary.extend(cluster3_rows(name, obs))
    for row in summaries:
        row["ari_vs_harmony"] = adjusted_rand_score(partitions["Harmony"], partitions[row["space"]])
        row["vote_gap_pp"] = row["knn_accuracy_pct"] - row["cross_sample_accuracy_pct"]
    print("两空间分区 ARI", summaries[1]["ari_vs_harmony"])
    for stem, rows in (("metrics", summaries), ("by_class", per_class), ("cluster3", boundary)):
        if not rows:
            continue
        path = TABLE / f"19_{stem}.csv"
        tmp = path.with_suffix(".tmp.csv")
        df = pd.DataFrame(rows)
        df.to_csv(tmp, index=False, float_format="%.12g")
        pd.testing.assert_frame_equal(df, pd.read_csv(tmp), check_dtype=False, atol=1e-9)
        tmp.replace(path)
        print(path.name, df.round(5).to_string(index=False))
    packages = ["scanpy", "anndata", "numpy", "scipy", "pandas", "scikit-learn", "umap-learn",
                "pynndescent", "leidenalg", "igraph", "numba", "torch", "matplotlib"]
    ref_hash = hashlib.sha256((TABLE/"16b_benchmark.csv").read_text().encode()).hexdigest()
    save_json(TABLE / "19_analysis.json", dict(versions={p: version(p) for p in packages}, vote_k=K,
              graph_k=15, seed=0, resolution=0.8, metric="euclidean", min_dist=0.5, spread=1., maxiter=200,
              reference_16b_sha256_lf=ref_hash))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=[*SPACES, "all", "tables"], default="all")
    parser.add_argument("--resume-votes", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(4)
    for space in SPACES:
        if args.stage in ("all", space):
            compare(space, args.resume_votes)
            gc.collect()
    if args.stage in ("all", "tables"):
        publish_tables()
