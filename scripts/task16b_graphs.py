"""任务 16B/C。逐档重建图与聚类，只在本地保存逐细胞结果。"""

import argparse
import gc
import json
from importlib.metadata import version
from pathlib import Path
from time import monotonic

import anndata as ad
import h5py
import harmonypy as hm
import leidenalg as la
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score
from scipy import sparse

from batch_diagnostics import local_fractions

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/processed"
CACHE = ROOT / "tmp/task16b"
TABLES = ROOT / "results/tables"
# 固定原分析的随机种子与图参数。未校正与 theta=0 对应不同模型。
SEED = 0
BENCH = ("raw", "theta05", "theta1", "baseline", "theta4", "theta8")
SENS = ("baseline", "pc20", "pc50", "res06", "res10", "hvg2000")
THETA = dict(zip(BENCH, [None, 0.5, 1., 2., 4., 8.], strict=True))
PACKAGES = ("anndata", "scanpy", "harmonypy", "leidenalg", "igraph", "scikit-learn",
            "pynndescent", "numpy", "numba")


def inputs():
    with h5py.File(DATA / "adata_annotated.h5ad") as f:
        obs = ad.io.read_elem(f["obs"])[["Sample", "Sample_Origin", "Cell_type", "leiden"]]
        graph = ad.io.read_elem(f["obsp/connectivities"])
    with h5py.File(DATA / "adata_pca_batch_pc030.h5ad") as f:
        base_obs = ad.io.read_elem(f["obs"])
        pd.testing.assert_frame_equal(obs[base_obs.columns], base_obs, check_categorical=False)
        pca = f["obsm/X_pca"][()]
        ref_graph = ad.io.read_elem(f["obsp/neighbors_harmony_connectivities"])
        raw_graph = ad.io.read_elem(f["obsp/neighbors_uncorrected_connectivities"])
        meta = ad.io.read_elem(f["uns/harmony"])
        assert meta["key"] == "Sample" and meta["seed"] == SEED and meta["n_pcs"] == 30
        assert meta["max_iter_harmony"] == 20 and meta["ncores"] == 4
        assert (graph != ref_graph).nnz == 0, "任务 4 与最终图不同，需要分开评估"
    assert pca.shape == (96699, 100) and obs.index.is_unique
    assert obs.Sample.nunique() == obs.leiden.nunique() == 26
    assert obs.Cell_type.eq("NK cells").sum() == 8393
    print("定版与任务 4 图一致，PCA", pca.shape, "样本、簇各 26，NK 8393")
    return obs, pca, graph, raw_graph, len(meta["objective"]) - 1


def pca2000(obs, resume):
    # 严格复用任务 3 的第二套 HVG 和任务 4 的 100 维随机化 PCA。
    path = CACHE / "hvg2000_pca.npy"
    if resume and path.is_file():
        scores = np.load(path)
        assert scores.shape == (len(obs), 100) and np.isfinite(scores).all()
        return scores
    with h5py.File(DATA / "adata_norm.h5ad") as f:
        var = ad.io.read_elem(f["var"])
        mask = var["highly_variable_2000"].to_numpy(bool)
        assert mask.sum() == 2000 and var.loc[mask, "highly_variable"].all()
        assert ad.io.read_elem(f["obs"]).index.equals(obs.index)
        x = ad.io.sparse_dataset(f["X"])
        # 稠密工作数组由本地磁盘承载，先取列再稠密化，逐段释放页缓存。
        dense = np.memmap(CACHE / "hvg2000_work.bin", mode="w+", shape=(len(obs), mask.sum()), dtype=np.float32)
        for i in range(0, len(obs), 1024):
            x[i:i + 1024, :][:, mask].toarray(out=dense[i:i + 1024])
        dense.flush()
    a = ad.AnnData(dense)
    print("重算 HVG 子矩阵", dense.shape)
    sc.pp.scale(a, zero_center=True, max_value=10)
    sc.pp.pca(a, n_comps=100, svd_solver="randomized", random_state=SEED)
    print("HVG 2000，前30 PC 累积方差", a.uns["pca"]["variance_ratio"][:30].sum())
    tmp = path.with_suffix(".tmp.npy")
    np.save(tmp, a.obsm["X_pca"])
    tmp.replace(path)
    return a.obsm["X_pca"].copy()


def rebuild(scores, obs, theta):
    # 每次从未校正 PC 开始，样本是唯一协变量，保持其余超参数不变。
    harmony = hm.run_harmony(scores, obs[["Sample"]], "Sample", theta=theta,
                             max_iter_harmony=20, random_state=SEED, ncores=4, verbose=False)
    coords = np.array(harmony.Z_corr, dtype=np.float32, order="C", copy=True)
    n_iter = len(harmony.objective_harmony) - 1
    np.testing.assert_allclose(harmony.Z_orig, scores, rtol=1e-5, atol=1e-6)
    assert coords.shape == scores.shape and np.isfinite(coords).all()
    del harmony
    print(f"Harmony theta={theta}，{n_iter}/20 轮，坐标 {coords.shape}，开始构图")
    obj = ad.AnnData(obs=pd.DataFrame(index=obs.index), obsm={"X_pca_harmony": coords})
    sc.pp.neighbors(obj, n_neighbors=15, n_pcs=coords.shape[1], use_rep="X_pca_harmony",
                    metric="euclidean", method="umap", random_state=SEED)
    return obj.obsp["connectivities"], n_iter


def evaluate(name, obs, pca, ref_graph, raw_graph, base_iter, resume):
    pc = {"pc20": 20, "pc50": 50}.get(name, 30)
    resolution = {"res06": 0.6, "res10": 1.0}.get(name, 0.8)
    hvg = 2000 if name == "hvg2000" else 3000
    theta = THETA.get(name, 2.)
    ref = obs.leiden.to_numpy(dtype=int)
    if name == "raw":
        graph, n_iter = raw_graph, 0
    elif name in ("baseline", "res06", "res10"):
        graph, n_iter = ref_graph, base_iter
    else:
        path = CACHE / f"{name}_graph.npz"
        if resume and path.is_file():
            with np.load(path) as d:
                np.testing.assert_array_equal(d["param"], [pc, theta, hvg])
                np.testing.assert_array_equal(d["names"], obs.index)
                graph = sparse.csr_matrix((d["values"], d["indices"], d["ptr"]), shape=ref_graph.shape)
                n_iter = int(d["iterations"])
            print("复用已完成的图", name, graph.nnz)
        else:
            pcs = pca2000(obs, resume) if hvg == 2000 else pca
            graph, n_iter = rebuild(pcs[:, :pc].copy(), obs, theta)
            graph = graph.tocsr()
            tmp = path.with_suffix(".tmp.npz")
            np.savez(tmp, param=[pc, theta, hvg], names=obs.index.to_numpy(dtype=str),
                     values=graph.data, indices=graph.indices, ptr=graph.indptr, iterations=n_iter)
            tmp.replace(path)
            del pcs
            gc.collect()
    assert graph.shape == (len(obs), len(obs))
    obj = ad.AnnData(obs=obs.copy(), obsp={"connectivities": graph})
    obj.uns["neighbors_check"] = {"connectivities_key": "connectivities"}
    m = local_fractions(obj, "check")
    metrics = dict(same_sample_pct=m.same_sample_pct.mean(), same_type_pct=m.same_type_pct.mean(),
                   nk_same_type_pct=m.loc[obs.Cell_type.eq("NK cells"), "same_type_pct"].mean())
    if name in ("raw", "baseline"):
        # 定版与无校正基线必须逐项复现任务 4 的三个数值。
        source = pd.read_csv(TABLES / "04b_batch_diagnostics_pc030.csv").set_index("group")
        col = "before_" if name == "raw" else "after_"
        expected = [source.loc["all", col + "same_sample_pct"],
                    source.loc["all", col + "same_type_pct"], source.loc["NK cells", col + "same_type_pct"]]
        np.testing.assert_allclose(list(metrics.values()), expected, atol=6e-7, rtol=0)
    print(name, {k: round(v, 4) for k, v in metrics.items()}, "Leiden", resolution)
    del m
    gc.collect()
    if name == "baseline":
        labels = ref
    else:
        # 和任务 5 相同的加权无向 RB 分区及收敛条件。
        sc.tl.leiden(obj, resolution=resolution, random_state=SEED, key_added="partition",
                     adjacency=graph, flavor="leidenalg", directed=False, use_weights=True,
                     n_iterations=-1, partition_type=la.RBConfigurationVertexPartition)
        labels = obj.obs.partition.to_numpy(dtype=int)
    row = dict(setting=name, hvg=hvg, pcs=pc, resolution=resolution, theta=theta,
               harmony_iterations=n_iter, n_cells=len(obs), n_clusters=len(np.unique(labels)),
               **metrics, ari_vs_final=adjusted_rand_score(ref, labels))
    print(json.dumps(row, ensure_ascii=False))
    # 每档独立写入后再改名，避免中断时半成品被后续统计读取。
    tmp = CACHE / f"{name}.tmp.npz"
    np.savez_compressed(tmp, obs_names=obs.index.to_numpy(dtype=str), labels=labels,
                        summary=json.dumps(row))
    tmp.replace(CACHE / f"{name}.npz")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume", action="store_true", help="输入与代码均未变动时续跑")
    parser.add_argument("--stage", choices=["all", "sensitivity", "benchmark"], default="all")
    args = parser.parse_args()
    CACHE.mkdir(exist_ok=True, parents=True)
    print({k: version(k) for k in PACKAGES})
    assert version("harmonypy") == "2.1.0", "请核对任务 4 使用的 Harmony 默认值"
    data = inputs()
    # 基准和敏感性严格串行，定版标签和图只取一次。
    blocks = {"benchmark": BENCH, "sensitivity": SENS}
    for block, settings in blocks.items():
        if args.stage not in ("all", block):
            continue
        rows = []
        for name in settings:
            t = monotonic()
            path = CACHE / f"{name}.npz"
            if not (path.exists() and (args.resume or (args.stage == "all" and
                    block == "sensitivity" and name == "baseline"))):
                print("开始", name)
                evaluate(name, *data, resume=args.resume)
                gc.collect()
            with np.load(path, allow_pickle=False) as result:
                np.testing.assert_array_equal(result["obs_names"], data[0].index)
                row = json.loads(result["summary"].item())
                assert row["setting"] == name
                if name == "baseline":
                    np.testing.assert_array_equal(result["labels"], data[0].leiden.to_numpy(dtype=int))
                    assert row["theta"] == 2 and row["pcs"] == 30 and row["hvg"] == 3000
                np.testing.assert_allclose(adjusted_rand_score(data[0].leiden, result["labels"]),
                                           row["ari_vs_final"])
                rows.append(row)
            print(f"{name} 回读完成，耗时 {monotonic()-t:.1f} 秒")
        output = TABLES / f"16b_{block}.csv"
        tmp = output.with_suffix(".tmp.csv")
        pd.DataFrame(rows).to_csv(tmp, index=False, float_format="%.12g")
        tmp.replace(output)
        print(output.name, len(pd.read_csv(output)), "档")


if __name__ == "__main__":
    main()
