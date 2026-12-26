"""任务 16A。巨噬细胞子集的两种空间、三档分辨率与配对组成。"""
import gc
import argparse
import os
from pathlib import Path

for var in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "2"

import anndata as ad
import h5py
import harmonypy as hm
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.metrics import adjusted_rand_score
import leidenalg as la
from task14_replication import exact_p
from scipy.stats import false_discovery_control

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "results/tables"
WORK = ROOT / "tmp/task16a"
FILE = ROOT / "data/processed/adata_annotated.h5ad"
RESOLUTIONS = (0.6, 0.8, 1.0)
SPACES = ("uncorrected", "harmony")
KEYS = {(sp, r): f"{sp}_{int(10*r)}" for sp in SPACES for r in RESOLUTIONS}
GENES = """HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 VEGFA SPP1 IL10 CD163 MRC1 TREM2 APOE
CXCL9 VEGFB MARCO FABP4 PPARG MSR1 FOLR2 CD14 C1QA C1QC APOC1 FTL FTH1 CD68""".split()


def save(frame, name):
    """仅发布聚合结果，写完每张表立即回读行数。"""
    dest = TAB / f"16a_{name}.csv"
    temp = dest.with_suffix(".tmp.csv")
    frame.to_csv(temp, index=False, float_format="%.11g")
    assert pd.read_csv(temp).shape == frame.shape
    temp.replace(dest)
    print(dest.name, frame.shape)


def inputs():
    """任务 8 的本地对象仅用于恢复患者配对，表格不写入患者或样本标识。"""
    with h5py.File(FILE) as f:
        obs = ad.io.read_elem(f["obs"])
        genes = ad.io.read_elem(f["var"]).index
        assert obs.index.is_unique and genes.is_unique and (len(obs), len(genes)) == (96699, 29634)
        ix = np.flatnonzero(obs.leiden.astype(int).isin([2, 4, 16]))
        o = obs.iloc[ix][["Sample", "Sample_Origin", "leiden"]].astype(str).copy()
        o["original"] = o.leiden.astype(int)
        assert o.original.value_counts().to_dict() == {2: 10216, 4: 7922, 16: 855}
        assert o.Sample_Origin.eq("nLung").sum() == 12507 and len(o) == 18993
    with h5py.File(FILE.with_name("adata_tnk.h5ad")) as f:
        m = ad.io.read_elem(f["obs"])[["Sample", "Sample_Origin", "patient"]].astype(str).drop_duplicates()
    meta = m.rename(columns={"Sample_Origin": "origin"}).set_index("Sample")
    assert meta.index.is_unique and len(meta) == o.Sample.nunique() == 26
    assert o.Sample.map(meta.origin).equals(o.Sample_Origin)
    pairs = m.query("Sample_Origin in ['nLung','tLung']").pivot(
        index="patient", columns="Sample_Origin", values="Sample").dropna().reset_index()
    pairs = pairs.rename(columns={"nLung": "normal", "tLung": "tumor"})
    assert len(pairs) == pairs.patient.nunique() == 10
    print("原簇", o.original.value_counts().to_dict(), "样本数", len(meta), "配对", len(pairs))
    return ix, genes, o, meta, pairs


def read_rows(ix, key):
    """按 H5AD 实际压缩方向分块读取，只保留原簇 2、4、16 的行。"""
    with h5py.File(FILE) as f:
        x = ad.io.sparse_dataset(f[key])
        if x.format == "csc":
            blocks = [x[:, i:i+256][ix] for i in range(0, x.shape[1], 256)]
            a = sparse.hstack(blocks, format="csc")
            del blocks
        else:
            ptr = np.r_[0, np.cumsum(np.diff(f[key]["indptr"][:])[ix])].astype(np.int32)
            data = np.empty(ptr[-1], dtype=x.dtype)
            cols = np.empty(ptr[-1], dtype=np.int32)
            for i in range(0, len(ix), 512):
                part = ix[i:i+512]
                sub = x[part[0]:part[-1]+1, :][part - part[0]]
                target = slice(ptr[i], ptr[i+len(part)])
                data[target] = sub.data
                cols[target] = sub.indices
            a = sparse.csr_matrix((data, cols, ptr), shape=(len(ix), x.shape[1]))
    a.sort_indices()
    assert a.has_canonical_format and a.data.min() > 0
    print(key, a.shape, a.nnz, a.dtype)
    return a


def cached_matrix(name, ix, key, resume):
    """中断续跑仅限同一输入。原始稀疏矩阵及逐细胞数据始终留在本地。"""
    dest = WORK / (name + ".npz")
    if resume and dest.exists():
        a = sparse.load_npz(dest)
        print("复用本地", name, a.shape, a.nnz)
    else:
        a = read_rows(ix, key)
        tmp = dest.with_suffix(".tmp.npz")
        sparse.save_npz(tmp, a, compressed=False)
        tmp.replace(dest)
    assert a.shape == (18993, 29634) and a.nnz == 47588233
    return a


def hvg_blocked(counts, n_top=2000):
    """单批次 Seurat v3。全部基因共同拟合一次，逐块调用与 Scanpy 相同的截断统计。"""
    from fast_array_utils import stats
    from scanpy.preprocessing._highly_variable_genes import clip_square_sum
    from skmisc.loess import loess

    n, p = counts.shape
    assert counts.format == "csc" and np.issubdtype(counts.dtype, np.integer)
    mean, var = stats.mean_var(counts, axis=0, correction=1)
    positive = var > 0
    fit = loess(np.log10(mean[positive]), np.log10(var[positive]), span=.3, degree=2)
    fit.fit()
    sd = np.ones(p)
    sd[positive] = np.sqrt(10 ** fit.outputs.fitted_values)
    limit = mean + sd * np.sqrt(n)
    score = np.empty(p)
    for j in range(0, p, 128):
        part = slice(j, j+128)
        ss, s = clip_square_sum(counts[:, part], limit[part])
        score[part] = (1 / ((n-1) * sd[part]**2)) * (n*mean[part]**2 + ss - 2*s*mean[part])
    assert np.isfinite(score).all()
    return np.argsort(np.argsort(-score)) < n_top, score


def prepare(resume):
    """沿用任务 8 的 Seurat v3 HVG 和不缩放的 log1p(CP10k) PCA。"""
    ix, genes, obs, _, _ = inputs()
    pos = genes.get_indexer(GENES)
    assert pos.min() >= 0
    checkpoint = WORK / "hvg.npz"
    if resume and checkpoint.exists():
        with np.load(checkpoint) as data:
            np.testing.assert_array_equal(data["ix"], ix)
            np.testing.assert_array_equal(data["genes"], GENES)
            raw, library, sel = (data[k] for k in ("raw", "library", "sel"))
    else:
        counts = cached_matrix("counts", ix, "layers/counts", resume)
        raw = counts[:, pos].toarray()
        library = np.asarray(counts.sum(axis=1)).ravel()
        probe = counts[:, ::32].copy()
        sel, _ = hvg_blocked(counts)
        del counts
        gc.collect()
        # 抽取均匀间隔的基因，与未分块的官方全流程比较数值和入选集合。
        keep, scores = hvg_blocked(probe, 100)
        check = sc.pp.highly_variable_genes(ad.AnnData(probe), flavor="seurat_v3",
                                            n_top_genes=100, inplace=False)
        np.testing.assert_allclose(scores, check.variances_norm, atol=1e-11, rtol=1e-11)
        np.testing.assert_array_equal(keep, check.highly_variable)
        print("HVG 分块复核", len(keep), "基因，最大误差", np.abs(scores-check.variances_norm).max())
        tmp = checkpoint.with_suffix(".tmp.npz")
        np.savez(tmp, ix=ix, genes=GENES, raw=raw, library=library, sel=sel)
        tmp.replace(checkpoint)
    assert sel.sum() == 2000
    print("原始 UMI", int(library.sum()), "HVG", int(sel.sum()))
    gc.collect()
    x = cached_matrix("expression", ix, "X", resume)
    panel = x[:, pos].toarray()
    np.testing.assert_allclose(panel, np.log1p(raw * 10000. / library[:, None]), atol=2e-5, rtol=2e-5)
    a = ad.AnnData(x[:, sel], obs=obs, var=pd.DataFrame(index=genes[sel]))
    del x
    gc.collect()
    sc.pp.pca(a, n_comps=50, svd_solver="arpack", random_state=0)
    v = a.uns["pca"]["variance_ratio"]
    scores = a.obsm["X_pca"][:, :20].copy()
    assert scores.shape == (18993, 20) and np.isfinite(scores).all()
    save(pd.DataFrame(dict(pc=np.arange(1, 51), variance_ratio=v, cumulative=v.cumsum())), "pca")
    np.savez(WORK / "features.tmp.npz", scores=scores, panel=panel, raw=raw,
             genes=GENES, selected=sel[pos], ix=ix)
    (WORK / "features.tmp.npz").replace(WORK / "features.npz")
    print("前 20/50 个 PC 累计解释方差", v.cumsum()[[19, 49]])


def neighbor_weights(graph, labels):
    """先逐细胞按边权求同组比例，再等权平均。"""
    g = graph.copy()
    g.setdiag(0)
    g.eliminate_zeros()
    i = np.repeat(np.arange(g.shape[0]), np.diff(g.indptr))
    weights = g.data * (labels[i] == labels[g.indices])
    degree = np.bincount(i, weights=g.data)
    assert degree.min() > 0
    return 100 * np.mean(np.bincount(i, weights=weights) / degree)


def paired_clr(obs, y, pairs, space):
    """只对 10 对手术样本做替零和 CLR。非配对样本参与构图，不参与组成检验。"""
    counts = pd.crosstab(obs.Sample, y)
    assert counts.to_numpy().sum() == len(obs) and counts.shape[0] == 26
    # 先按患者顺序放 10 份正常肺，再放相同顺序的 10 份手术肿瘤。
    order = pd.Index([*pairs.normal, *pairs.tumor])
    assert order.is_unique and len(order) == 20
    n = counts.loc[order].to_numpy()
    assert n.sum(1).min() > 0
    p = n / n.sum(axis=1, keepdims=True)
    zero = n == 0
    delta = np.where(zero, np.inf, p).min(axis=1, keepdims=True) / 2
    scale = 1 - zero.sum(axis=1, keepdims=True) * delta
    print("手术配对巨噬细胞", n[:10].sum(), n[10:].sum(), "最小分母", n.sum(1).min(),
          "最小替零后剩余质量", scale.min(), "零值数", zero.sum())
    assert scale.min() > 0
    filled = np.where(zero, delta, p*scale)
    np.testing.assert_allclose(filled.sum(1), 1, atol=1e-12, rtol=0)

    def contrast(mat):
        log = np.log(mat)
        clr = log - log.mean(axis=1, keepdims=True)
        np.testing.assert_allclose(clr.sum(1), 0, atol=1e-11, rtol=0)
        diff = clr[10:] - clr[:10]
        prob = np.array([exact_p(v) for v in diff.T])
        return diff, prob, false_discovery_control(prob, method="bh")

    d, prob, q = contrast(filled)
    # 另用统一加半个计数检查稀疏亚群，保留该结果供对照，不据此选分区。
    d_half, _, q_half = contrast(n + .5)
    return pd.DataFrame(dict(space=space, cluster=counts.columns, n_pairs=10,
        normal_median_pct=np.median(p[:10], axis=0)*100, tumor_median_pct=np.median(p[10:], axis=0)*100,
        median_delta_pp=np.median(p[10:] - p[:10], axis=0)*100,
        normal_samples_present=(n[:10]>0).sum(0), tumor_samples_present=(n[10:]>0).sum(0),
        median_delta_clr_tumor_minus_normal=np.median(d, axis=0),
        n_pairs_positive_clr=(d>0).sum(0), n_pairs_negative_clr=(d<0).sum(0),
        p_value=prob, q_bh=q, bh_family_size=len(q),
        half_count_median_delta_clr=np.median(d_half, axis=0), half_count_q_bh=q_half))


def cluster(resume):
    ix, _, obs, _, pairs = inputs()
    with np.load(WORK / "features.npz") as d:
        np.testing.assert_array_equal(d["ix"], ix)
        scores = d["scores"]
    a = ad.AnnData(scores, obs=obs)
    a.obsm["uncorrected"] = scores
    comparisons, sizes, effects = [], [], []
    for sp in SPACES:
        graph = f"neighbors_{sp}"
        path = WORK / f"{graph}.npz"
        if resume and path.exists():
            a.uns[graph] = {"connectivities_key": graph + "_connectivities"}
            a.obsp[graph + "_connectivities"] = sparse.load_npz(path)
            print("复用邻居图", sp)
        else:
            if sp == "harmony":
                h = hm.run_harmony(scores, a.obs[["Sample"]], "Sample", ncores=2, max_iter_harmony=20,
                                   random_state=0, verbose=False)
                a.obsm[sp] = np.array(h.Z_corr, dtype=np.float32, order="C", copy=True)
                assert np.isfinite(a.obsm[sp]).all() and a.obsm[sp].shape == scores.shape
                print("Harmony 轮数", len(h.objective_harmony) - 1)
                del h
            sc.pp.neighbors(a, use_rep=sp, n_pcs=20, n_neighbors=15, method="umap",
                            metric="euclidean", random_state=0, key_added=graph)
            tmp = path.with_suffix(".tmp.npz")
            sparse.save_npz(tmp, a.obsp[a.uns[graph]["connectivities_key"]])
            tmp.replace(path)
        g = a.obsp[a.uns[graph]["connectivities_key"]]
        same_sample = neighbor_weights(g, obs.Sample.to_numpy())
        same_parent = neighbor_weights(g, obs.original.to_numpy())
        for r in RESOLUTIONS:
            k = KEYS[sp, r]
            label_file = WORK / f"{k}.npy"
            if resume and label_file.exists():
                a.obs[k] = np.load(label_file).astype(str)
            else:
                # 直接传入连通权重，续跑时无需恢复距离矩阵或重建邻居图。
                sc.tl.leiden(a, adjacency=g, key_added=k, random_state=0, resolution=r,
                             flavor="leidenalg", directed=False, use_weights=True, n_iterations=-1,
                             partition_type=la.RBConfigurationVertexPartition)
                tmp = label_file.with_suffix(".tmp.npy")
                np.save(tmp, a.obs[k].to_numpy(dtype=int))
                tmp.replace(label_file)
            y = a.obs[k].astype(int)
            print(k, "簇数", y.nunique(), "规模", y.value_counts().min(), y.value_counts().max())
            for c in sorted(y.unique()):
                sub = obs.loc[y.eq(c)]
                peak = sub.Sample.value_counts().max() / len(sub)
                sizes.append(dict(space=sp, resolution=r, cluster=c, cells=len(sub),
                                  n_samples=sub.Sample.nunique(), max_sample_pct=100*peak,
                                  **{f"from_{j}": sum(sub.original == j) for j in (2, 4, 16)}))
            # 使用任务 8 的乘法替零、CLR、精确双侧符号秩检验及每个分区独立 BH。
            paired = paired_clr(obs, y, pairs, sp)
            assert paired.n_pairs.eq(10).all() and paired.q_bh.between(0, 1).all()
            effects.append(paired.assign(resolution=r))
            comparisons.append(dict(space=sp, resolution=r, clusters=y.nunique(),
                                    same_sample_weight_pct=same_sample, same_parent_weight_pct=same_parent,
                                    ari_vs_original=adjusted_rand_score(obs.original, y)))
    for row in comparisons:
        sp, r = row["space"], row["resolution"]
        row["ari_vs_0_8_same_space"] = adjusted_rand_score(a.obs[KEYS[sp, r]], a.obs[KEYS[sp, 0.8]])
        row["ari_across_spaces"] = adjusted_rand_score(*(a.obs[KEYS[s, r]] for s in SPACES))
    print(pd.DataFrame(comparisons).round(4).to_string(index=False))
    save(pd.DataFrame(comparisons), "space_comparison")
    save(pd.DataFrame(sizes), "cluster_sizes")
    save(pd.concat(effects, ignore_index=True), "paired_clr")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume", action="store_true", help="仅在输入和参数不变时复用本地缓存")
    args = parser.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    TAB.mkdir(parents=True, exist_ok=True)
    if not (args.resume and (WORK / "features.npz").exists()):
        prepare(args.resume)
    gc.collect()
    cluster(args.resume)
