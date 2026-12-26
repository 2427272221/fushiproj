"""任务 19。默认核验公开汇总，--local 另从完整分片、邻居和图独立复算。"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results/tables"
LOCAL = ROOT / "data/interim/19_local"
SPACES = ("Harmony", "Geneformer", "PCA")
N, NK, LIMIT = 96699, 8393, 2048


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-7)


def check_tables():
    def load(stem):
        return json.loads((TABLE / f"19_{stem}.json").read_text(encoding="utf-8"))

    c, run, params = map(load, ("coverage", "inference", "analysis"))
    assert c["cells"] == run["selected_cells"] == N
    assert run["max_tokens"] == LIMIT and run["layer"] == 5
    assert run["pilot_cells"] == 1000 and run["actual_forward_s"] > run["pilot_s"] > 0
    close(run["pilot_s"] * N / 1000 / 3600, run["extrapolate_full_h"])
    assert params["vote_k"] == params["graph_k"] == 15 and params["resolution"] == .8
    assert params["metric"] == "euclidean" and params["seed"] == 0
    assert 0 < c["umi_input"] <= c["umi_mapped"] <= c["umi"]
    close(c["pct_symbols"], 100 * c["mapped_symbols"] / c["genes"])
    close(c["pct_umi_mapped"], 100 * c["umi_mapped"] / c["umi"])
    close(c["pct_umi_input"], 100 * c["umi_input"] / c["umi"])
    close(c["pct_truncated"], 100 * c["truncated_cells"] / N)
    m = pd.read_csv(TABLE / "19_metrics.csv").set_index("space", verify_integrity=True)
    b = pd.read_csv(TABLE / "19_by_class.csv").set_index(["space", "author_type"], verify_integrity=True)
    boundary = pd.read_csv(TABLE / "19_cluster3.csv").set_index(["space", "source_author_type"], verify_integrity=True)
    assert len(boundary) == 6 and (boundary.to_nk_pct + boundary.to_t_pct <= 100+1e-7).all()
    close(m.vote_gap_pp, m.knn_accuracy_pct - m.cross_sample_accuracy_pct)
    assert set(m.index) == set(b.index.get_level_values(0)) == set(SPACES)
    assert len(b) == 24 and (m.n_cells == N).all() and (m.n_nk == NK).all()
    for df in (m, b, boundary):
        assert np.isfinite(df.values).all()
        assert df.filter(regex="_pct$").apply(lambda s: s.between(0, 100)).all().all()
    for name in SPACES:
        assert boundary.loc[name].n_cells.to_dict() == {"NK cells": 7762, "T lymphocytes": 2280}
        g = b.loc[name].sort_index()
        shared = ["n_cells", "median_mapped_genes", "truncated_pct"]
        pd.testing.assert_frame_equal(g[shared], b.loc["Harmony"].sort_index()[shared])
        assert len(g) == 8 and g.n_cells.sum() == N and g.loc["NK cells", "n_cells"] == NK
        close(np.average(g.truncated_pct, weights=g.n_cells), c["pct_truncated"])
        for col, metric in [("recall_pct", "knn_accuracy_pct"),
                            ("cross_sample_recall_pct", "cross_sample_accuracy_pct")]:
            correct = g[col] * g.n_cells / 100
            close(correct, correct.round())
            close(100 * correct.round().sum() / N, m.loc[name, metric])
    ref = TABLE / "16b_benchmark.csv"
    assert hashlib.sha256(ref.read_text(encoding="utf-8").encode()).hexdigest() == params["reference_16b_sha256_lf"]
    cols = ["same_sample_pct", "same_type_pct", "nk_same_type_pct", "n_clusters", "ari_vs_final"]
    base = pd.read_csv(ref).set_index("setting")
    close(m.loc[["Harmony", "PCA"], cols], base.loc[["baseline", "raw"], cols])
    # 任务 16B 已确认定版分区与本轮全量 Harmony 的 ARI 为 1。
    close(m.ari_vs_harmony, m.ari_vs_final)
    with Image.open(ROOT / "results/figures/19_foundation_umap.png") as im:
        assert im.size == (3000, 2220)
        im.verify()
    print("三组、八大类、覆盖率、任务 16B 基准、图像核验通过")
    print("Geneformer 减 Harmony，比例差为百分点，ARI 为绝对差")
    print((m.loc["Geneformer"] - m.loc["Harmony"]).round(6).to_string())
    return m, b, c, run, boundary


def check_blocks(obs, c, run):
    from task19_prepare import REV, digest, verify

    verify()
    assert run["revision"] == REV
    fp = f"{REV}:v1-layer5-mean-fp32:{digest(LOCAL / 'tokens.npy')}"
    with np.load(LOCAL / "rows.npz") as z:
        np.testing.assert_array_equal(z["names"], obs.index)
        raw = z["raw_lengths"]
        np.testing.assert_array_equal(z["lengths"], np.minimum(raw, LIMIT))
    assert (raw > LIMIT).sum() == c["truncated_cells"]
    with np.load(LOCAL / "embedding.npz") as emb:
        np.testing.assert_array_equal(emb["rows"], np.arange(N))
        vectors = emb["vectors"]
    assert vectors.shape == (N, 256) and np.isfinite(vectors).all()
    # 直接按每块记录的行号回查最终向量，独立验证漏行、重行和错序。
    seen = np.zeros(N, dtype=np.int32)
    seconds = 0.
    for k, a in enumerate(range(0, N, 1000)):
        with np.load(LOCAL / "blocks" / f"part{k:03d}.npz") as part:
            ids = part["idx"]
            assert ids.shape == (min(1000, N-a),) and ((ids >= 0) & (ids < N)).all()
            assert part["fingerprint"].item() == fp
            np.add.at(seen, ids, 1)
            np.testing.assert_array_equal(part["vectors"], vectors[ids])
            seconds += part["seconds"].item()
    assert (seen == 1).all()
    close(seconds, run["actual_forward_s"])
    print(f"{k+1} 块，{seen.sum()} 行各出现一次，前向 {seconds / 3600:.4f} 小时")
    print("恰好到上限、实际截断", (raw == LIMIT).sum(), (raw > LIMIT).sum())
    return raw, vectors


def check_local(m, by_class, c, run, boundary):
    import h5py
    from scipy import sparse
    from sklearn.metrics import adjusted_rand_score
    from task19_prepare import SOURCE, read_obs

    with h5py.File(SOURCE) as f:
        obs = read_obs(f)
    raw, vectors = check_blocks(obs, c, run)
    codes, classes = pd.factorize(obs.Cell_type)
    samples = pd.factorize(obs.Sample)[0]
    nk = obs.Cell_type.eq("NK cells").to_numpy()
    tc = obs.Cell_type.eq("T lymphocytes").to_numpy()
    cluster3 = obs.leiden.to_numpy(int) == 3
    groups = {"NK cells": nk & cluster3, "T lymphocytes": tc & cluster3}
    for name in SPACES:
        row, g = m.loc[name], by_class.loc[name]
        with np.load(LOCAL / f"{name}_result.npz") as res, np.load(LOCAL / f"{name}_knn.npz") as knn:
            np.testing.assert_array_equal(res["names"], obs.index)
            np.testing.assert_array_equal(res["x"], knn["x"])
            np.testing.assert_array_equal(samples, knn["samples"])
            if name == "Geneformer":
                np.testing.assert_array_equal(res["x"], vectors)
            labels, neighbors = res["labels"], knn["ids"]
        assert len(np.unique(labels)) == row.n_clusters and neighbors.shape == (2, N, 15)
        close(adjusted_rand_score(codes, labels), row.ari_vs_author)
        close(adjusted_rand_score(obs.leiden, labels), row.ari_vs_final)
        for j, ids in enumerate(neighbors):
            assert ((0 <= ids) & (ids < N)).all() and (ids != np.arange(N)[:, None]).all()
            assert (np.diff(np.sort(ids, axis=1), axis=1) > 0).all()
            if j:
                assert (samples[ids] != samples[:, None]).all()
            # 按每个邻居在整行中出现的次数取最大值，原次序在平票时优先。
            votes = codes[ids]
            freq = np.stack([(votes == i).sum(1) for i in range(len(classes))], axis=1)
            winners = freq == freq.max(axis=1, keepdims=True)
            assert (winners.sum(1) > 1).sum() == row["cross_sample_ties" if j else "ties"]
            first = np.take_along_axis(winners, votes, axis=1).argmax(1)
            correct = votes[np.arange(N), first] == codes
            for label, mask in groups.items():
                col = "cross_sample_recall_pct" if j else "recall_pct"
                close(100 * correct[mask].mean(), boundary.loc[(name, label), col])
            for i, label in enumerate(classes):
                mask = codes == i
                close(100 * correct[mask].mean(), g.loc[label, "cross_sample_recall_pct" if j else "recall_pct"])
                close(100 * (raw[mask] > LIMIT).mean(), g.loc[label, "truncated_pct"])
            print(name, "排同样本" if j else "普通", "正确数", correct.sum(), "NK 正确数", correct[nk].sum())
        # 用归一化稀疏矩阵乘类别指示向量，独立复核按细胞等权的邻域均值。
        a = sparse.load_npz(LOCAL / f"{name}_graph.npz").astype(float)
        assert a.shape == (N, N) and a.nnz == row.graph_edges
        a.setdiag(0)
        a.eliminate_zeros()
        degree = np.asarray(a.sum(axis=1)).ravel()
        assert (degree > 0).all()
        a = sparse.diags(1 / degree) @ a
        for ids, key in [(samples, "same_sample_pct"), (codes, "same_type_pct")]:
            totals = a @ np.eye(ids.max()+1)[ids]
            values = 100 * totals[np.arange(N), ids]
            close(values.mean(), row[key])
            close(values[nk].mean(), row["nk_" + key])
            if key == "same_sample_pct":
                for label, mask in groups.items():
                    close(values[mask].mean(), boundary.loc[(name, label), key])
        close(100 * (a @ tc)[nk].mean(), row.nk_to_t_pct)
        for label, mask in groups.items():
            for key, target in [("to_nk_pct", nk), ("to_t_pct", tc)]:
                close(100 * (a @ target)[mask].mean(), boundary.loc[(name, label), key])
        print(name, "分区、双口径投票与加权邻域核验通过")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--local", action="store_true", help="从本地全量中间文件独立复算")
    args = parser.parse_args()
    result = check_tables()
    if args.local:
        check_local(*result)
