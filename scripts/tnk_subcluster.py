"""任务 8：T/NK 子集高变基因、校正对照、亚聚类和配对组成。"""

from pathlib import Path

import harmonypy as hm
import leidenalg
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests


SEED = 0
PCA_COMPONENTS = 50
N_PCS = 20
N_NEIGHBORS = 15
LEIDEN_RESOLUTIONS = (0.6, 0.8, 1.0)
SOURCE_CLUSTERS = (0, 1, 3, 9)
NK_MARKERS = ("FGFBP2", "KLRD1", "GNLY")
CHECK_MARKERS = ("PDCD1", "HAVCR2", "LAG3", "TOX", "ITGAE", "CXCR6", "SLC4A10")
DOTPLOT_MARKERS = (
    "CCR7", "SELL", "IL7R", "TCF7", "LTB", "FOXP3", "IL2RA", "CTLA4", "TIGIT",
    "GZMK", "GZMB", "GZMH", "PRF1", "CCL5", "PDCD1", "HAVCR2", "LAG3", "TOX",
    "ITGAE", "CXCR6", "CD69", "ZNF683", "FGFBP2", "KLRF1", "KLRD1", "GNLY",
    "TRDC", "TRGC1", "TRGC2", "SLC4A10", "KLRB1", "TRAV1-2",
)


def paths(root: Path) -> dict[str, Path]:
    """集中定义任务 8 的输入与输出路径。"""
    return {
        "input": root / "data/processed/adata_annotated.h5ad",
        "annotations": root / "results/tables/06_cluster_annotations.csv",
        "samples": root / "results/tables/07_samples.csv",
        "pairs": root / "results/tables/07_patient_pairs.csv",
        "tables": root / "results/tables",
        "figures": root / "results/figures",
        "adata": root / "data/processed/adata_tnk.h5ad",
    }


def save_adata(adata, target: Path) -> None:
    """先写临时文件，完整关闭后再替换检查点。"""
    temporary = target.with_suffix(".tmp.h5ad")
    adata.write_h5ad(temporary, compression="gzip")
    temporary.replace(target)
    print(f"AnnData 检查点：{target}，{target.stat().st_size / 2**20:.1f} MiB")


def marker_detection(matrix, gene_positions: list[int]) -> np.ndarray:
    """按原始 UMI 计数返回基因检出布尔矩阵。"""
    selected = matrix[:, gene_positions]
    if sparse.issparse(selected):
        return selected.toarray() > 0
    return np.asarray(selected) > 0


def prepare_subset(root: Path, source_path: Path | None = None):
    """提取原簇 0、1、3、9 并核实样本、患者与计数。"""
    file_paths = paths(root)
    source_path = source_path or file_paths["input"]
    if not source_path.exists():
        raise FileNotFoundError(source_path)

    source = sc.read_h5ad(source_path)
    required_obs = {"Sample", "Sample_Origin", "leiden", "cell_type_manual"}
    if not required_obs.issubset(source.obs.columns):
        raise KeyError(f"输入 obs 缺少列：{sorted(required_obs - set(source.obs.columns))}")
    if "counts" not in source.layers:
        raise KeyError("输入对象缺少 layers['counts'] 原始计数层")
    if not source.obs_names.is_unique or not source.var_names.is_unique:
        raise ValueError("输入细胞名或基因名不唯一")

    annotation = pd.read_csv(file_paths["annotations"]).set_index("cluster")
    original = pd.to_numeric(source.obs["leiden"], errors="raise").astype(int)
    expected = annotation.loc[list(SOURCE_CLUSTERS), "n_cells"].astype(int)
    observed = original.value_counts().reindex(SOURCE_CLUSTERS, fill_value=0).astype(int)
    print("原簇细胞数核对", observed.to_dict(), "任务 6 表", expected.to_dict())
    np.testing.assert_array_equal(observed.to_numpy(), expected.to_numpy())

    mask = original.isin(SOURCE_CLUSTERS).to_numpy()
    adata = source[mask].copy()
    adata.obs["original_cluster"] = original.loc[adata.obs_names].astype("int8").to_numpy()
    adata.obs["original_cluster_label"] = adata.obs["original_cluster"].map(annotation["label"])
    adata.obs["leiden"] = adata.obs["original_cluster"].astype(str).astype("category")

    sample_meta = pd.read_csv(file_paths["samples"]).set_index("sample")
    sample_to_patient = sample_meta["patient"]
    patient = adata.obs["Sample"].astype(str).map(sample_to_patient)
    if patient.isna().any():
        raise ValueError("任务 7 样本表未覆盖 T/NK 子集中的全部样本")
    adata.obs["patient"] = patient.astype(str).to_numpy()
    sample_origin = adata.obs["Sample"].astype(str).map(sample_meta["origin"])
    assert sample_origin.notna().all()
    assert sample_origin.astype(str).equals(adata.obs["Sample_Origin"].astype(str))

    cluster_counts = adata.obs["original_cluster"].value_counts().sort_index()
    print(f"子集 {adata.n_obs:,} 个细胞、{adata.n_vars:,} 个基因、{adata.obs['Sample'].nunique()} 个样本")
    print("子集簇数", cluster_counts.to_dict(), "合计", int(cluster_counts.sum()))
    assert adata.n_obs == int(expected.sum()) == 39_861
    assert cluster_counts.to_dict() == expected.sort_index().to_dict()
    assert "counts" in adata.layers
    assert sparse.issparse(adata.layers["counts"])
    assert adata.obs["patient"].notna().all()

    # 只保留本任务新建的邻居图，原始表达与原始注释仍完整保留。
    for key in list(adata.obsp.keys()):
        del adata.obsp[key]
    for key in ("neighbors", "neighbors_uncorrected", "neighbors_harmony", "neighbors_tnk"):
        adata.uns.pop(key, None)
    adata.uns["tnk_source"] = {
        "source_file": str(source_path),
        "source_clusters": np.array(SOURCE_CLUSTERS, dtype=np.int8),
        "source_cluster_counts": {str(k): int(v) for k, v in cluster_counts.items()},
    }
    return adata, sample_meta, pd.read_csv(file_paths["pairs"])


def select_features_and_pca(adata, table_dir: Path, figure_dir: Path):
    """在子集的原始 counts 上重选 2,000 个 HVG 并计算 50 个 PC。"""
    if not sparse.issparse(adata.layers["counts"]):
        raise TypeError("原始 counts 层应为稀疏矩阵")
    result = sc.pp.highly_variable_genes(
        adata,
        flavor="seurat_v3",
        n_top_genes=2000,
        layer="counts",
        subset=False,
        inplace=False,
    )
    adata.var["highly_variable_tnk"] = result["highly_variable"].astype(bool).to_numpy()
    adata.var["highly_variable_rank_tnk"] = result["highly_variable_rank"].to_numpy()
    selected_count = int(adata.var["highly_variable_tnk"].sum())
    print("子集 Seurat v3 HVG", selected_count, "原始计数 UMI", int(adata.layers["counts"].sum()))
    assert selected_count == 2000

    rows = []
    all_markers = list(dict.fromkeys((*CHECK_MARKERS, *NK_MARKERS, "CD3D")))
    for gene in all_markers:
        if gene not in adata.var_names:
            rows.append({"gene": gene, "present": False, "highly_variable_tnk": False,
                         "detection_pct": np.nan, "mean_log1p": np.nan})
            continue
        position = int(adata.var_names.get_loc(gene))
        detected = marker_detection(adata.layers["counts"], [position])[:, 0]
        expression = adata.X[:, position]
        mean_expression = float(np.asarray(expression.mean()).reshape(-1)[0])
        rows.append({
            "gene": gene,
            "present": True,
            "highly_variable_tnk": bool(adata.var.iloc[position]["highly_variable_tnk"]),
            "detection_pct": float(detected.mean() * 100),
            "mean_log1p": mean_expression,
        })
    marker_check = pd.DataFrame(rows)
    marker_check.to_csv(table_dir / "08_hvg_priority_markers.csv", index=False, float_format="%.8f")
    print("重点标记是否进入 HVG；未入选的仍保留供表达检查")
    print(marker_check.loc[marker_check.gene.isin(CHECK_MARKERS)].to_string(index=False))

    missing_required = [gene for gene in (*NK_MARKERS, "CD3D") if gene not in adata.var_names]
    if missing_required:
        raise ValueError(f"标记定义所需基因缺失：{missing_required}")

    sc.pp.pca(
        adata,
        n_comps=PCA_COMPONENTS,
        mask_var="highly_variable_tnk",
        svd_solver="arpack",
        random_state=SEED,
        key_added="X_pca_tnk",
    )
    scores = adata.obsm["X_pca_tnk"]
    variance_ratio = np.asarray(adata.uns["X_pca_tnk"]["variance_ratio"], dtype=float)
    assert scores.shape == (adata.n_obs, PCA_COMPONENTS) and np.isfinite(scores).all()
    assert variance_ratio.shape == (PCA_COMPONENTS,)
    print("PCA", scores.shape, "PC1–20 累计方差", f"{variance_ratio[:20].sum():.4%}",
          "PC1–25", f"{variance_ratio[:25].sum():.4%}",
          "PC1–50", f"{variance_ratio.sum():.4%}")
    variance = pd.DataFrame({
        "pc": np.arange(1, PCA_COMPONENTS + 1),
        "variance_ratio": variance_ratio,
        "cumulative_variance": np.cumsum(variance_ratio),
    })
    variance.to_csv(table_dir / "08_tnk_pca_variance.csv", index=False, float_format="%.10g")
    fig, axis = plt.subplots(figsize=(8, 5), constrained_layout=True)
    axis.plot(variance.pc, variance.variance_ratio, color="#2563eb", linewidth=1.5)
    axis.scatter(variance.pc, variance.variance_ratio, color="#2563eb", s=12)
    axis.axvspan(20, 30, color="#f59e0b", alpha=0.12, label="comparison range: 20–30 PCs")
    axis.set(xlabel="Principal component", ylabel="Explained variance ratio",
             title="T/NK subset PCA elbow")
    axis.legend(frameon=False)
    fig.savefig(figure_dir / "08_tnk_pca_elbow.png", dpi=250, bbox_inches="tight")
    plt.close(fig)
    print("PCA 方差图", figure_dir / "08_tnk_pca_elbow.png", "邻居分析采用", N_PCS, "PC")
    return marker_check


def leiden_partition(adata, graph_key: str, resolution: float, result_key: str) -> None:
    """按固定的带权无向 RBConfiguration 设置运行 Leiden。"""
    sc.tl.leiden(
        adata,
        resolution=resolution,
        random_state=SEED,
        key_added=result_key,
        neighbors_key=graph_key,
        flavor="leidenalg",
        directed=False,
        use_weights=True,
        n_iterations=-1,
        partition_type=leidenalg.RBConfigurationVertexPartition,
    )
    adata.uns[result_key]["params"].update(
        flavor="leidenalg",
        directed=False,
        use_weights=True,
        partition_type="RBConfigurationVertexPartition",
        neighbors_key=graph_key,
        random_state=SEED,
    )
    sizes = adata.obs[result_key].value_counts()
    assert sizes.sum() == adata.n_obs and sizes.min() > 0
    print(f"{result_key}：{len(sizes)} 簇，最小/中位/最大 {sizes.min():,}/"
          f"{sizes.median():,.0f}/{sizes.max():,}，合计 {sizes.sum():,}")


def build_space_comparison(adata):
    """用同一套 PC 数和邻居参数比较未校正、Harmony 两种空间。"""
    scores = np.asarray(adata.obsm["X_pca_tnk"][:, :N_PCS], dtype=np.float32)
    harmony_result = hm.run_harmony(
        scores,
        adata.obs[["Sample"]],
        "Sample",
        max_iter_harmony=20,
        random_state=SEED,
        ncores=4,
        verbose=False,
    )
    adjusted = np.array(harmony_result.Z_corr, dtype=np.float32, order="C", copy=True)
    np.testing.assert_allclose(harmony_result.Z_orig, scores, rtol=1e-5, atol=1e-6)
    assert adjusted.shape == scores.shape and np.isfinite(adjusted).all()
    adata.obsm["X_pca_harmony_tnk"] = adjusted
    objective = np.asarray(harmony_result.objective_harmony, dtype=float)
    print(f"Harmony：{scores.shape[0]:,} 个细胞、{N_PCS} PC、{len(objective)-1} 轮，"
          f"目标函数 {objective[0]:.3f} → {objective[-1]:.3f}")

    for space, representation in (
        ("uncorrected", "X_pca_tnk"),
        ("harmony", "X_pca_harmony_tnk"),
    ):
        graph_key = f"tnk_neighbors_{space}"
        sc.pp.neighbors(
            adata,
            use_rep=representation,
            n_pcs=N_PCS,
            n_neighbors=N_NEIGHBORS,
            metric="euclidean",
            method="umap",
            random_state=SEED,
            key_added=graph_key,
        )
        params = adata.uns[graph_key]["params"]
        assert params["n_neighbors"] == N_NEIGHBORS and params["n_pcs"] == N_PCS
        print(space, "邻居参数", params)
        umap_key = f"X_umap_tnk_{space}"
        sc.tl.umap(
            adata,
            neighbors_key=graph_key,
            key_added=umap_key,
            min_dist=0.5,
            spread=1.0,
            maxiter=200,
            random_state=SEED,
        )
        coordinates = adata.obsm[umap_key]
        assert coordinates.shape == (adata.n_obs, 2) and np.isfinite(coordinates).all()
        result_key = f"leiden_tnk_{space}_r0p8"
        leiden_partition(adata, graph_key, 0.8, result_key)

    positions = [int(adata.var_names.get_loc(gene)) for gene in (*NK_MARKERS, "CD3D")]
    detected = marker_detection(adata.layers["counts"], positions)
    adata.obs["nk_marker_count"] = detected[:, :3].sum(axis=1).astype("int8")
    adata.obs["cd3d_detected"] = detected[:, 3]
    adata.obs["nk_marker_defined"] = (adata.obs["nk_marker_count"].to_numpy() >= 2) & ~detected[:, 3]
    nk_n = int(adata.obs["nk_marker_defined"].sum())
    print("标记定义候选 NK：至少 2/3 个 FGFBP2/KLRD1/GNLY 检出且 CD3D 未检出，",
          nk_n, f"/{adata.n_obs:,} ({100*nk_n/adata.n_obs:.2f}%)")

    summary, cluster_rows = [], []
    sample = adata.obs["Sample"].astype(str).to_numpy()
    n_samples_total = int(pd.Series(sample).nunique())
    for space in ("uncorrected", "harmony"):
        cluster_key = f"leiden_tnk_{space}_r0p8"
        labels = adata.obs[cluster_key].astype(str).to_numpy()
        marker_nk = adata.obs["nk_marker_defined"].to_numpy(dtype=bool)
        for cluster in sorted(pd.unique(labels), key=lambda value: int(value)):
            mask = labels == cluster
            size = int(mask.sum())
            nk_count = int((marker_nk & mask).sum())
            sample_counts = pd.Series(sample[mask]).value_counts()
            sample_entropy = float(-(sample_counts / size * np.log(sample_counts / size)).sum())
            sample_top_pct = float(sample_counts.max() / size * 100)
            purity = nk_count / size if size else 0.0
            recall = nk_count / max(nk_n, 1)
            f1 = 2 * purity * recall / (purity + recall) if purity + recall else 0.0
            cluster_rows.append({
                "space": space,
                "cluster": int(cluster),
                "n_cells": size,
                "n_marker_defined_nk": nk_count,
                "nk_purity_pct": purity * 100,
                "marker_nk_recall_pct": recall * 100,
                "nk_f1": f1,
                "n_samples": int(sample_counts.size),
                "largest_sample": str(sample_counts.index[0]),
                "largest_sample_pct": sample_top_pct,
                "sample_entropy": sample_entropy,
                "sample_entropy_norm": sample_entropy / np.log(n_samples_total),
            })

        table = pd.DataFrame([row for row in cluster_rows if row["space"] == space])
        eligible = table.loc[(table.n_marker_defined_nk > 0) &
                             (table.n_samples >= 2) &
                             (table.largest_sample_pct < 90)]
        candidates = eligible if not eligible.empty else table.loc[table.n_marker_defined_nk > 0]
        if candidates.empty:
            best = None
            passes = False
        else:
            best = candidates.sort_values(
                ["nk_purity_pct", "marker_nk_recall_pct", "nk_f1"],
                ascending=False,
                kind="mergesort",
            ).iloc[0]
            passes = bool(best.n_samples >= 2 and best.largest_sample_pct < 90)

        graph_key = f"tnk_neighbors_{space}"
        connectivity = adata.obsp[adata.uns[graph_key]["connectivities_key"]].tocsr(copy=True)
        connectivity.setdiag(0)
        connectivity.eliminate_zeros()
        degrees = np.asarray(connectivity.sum(axis=1)).reshape(-1)
        rows = np.repeat(np.arange(adata.n_obs), np.diff(connectivity.indptr))
        same_sample = sample[rows] == sample[connectivity.indices]
        same_weight = np.bincount(rows, weights=connectivity.data * same_sample, minlength=adata.n_obs)
        same_pct = np.divide(same_weight, degrees, out=np.zeros_like(same_weight), where=degrees > 0)
        selected_nk = adata.obs["nk_marker_defined"].to_numpy(dtype=bool)
        summary.append({
            "space": space,
            "n_leiden_clusters_r0p8": int(table.shape[0]),
            "n_marker_defined_nk": nk_n,
            "best_nk_cluster": int(best.cluster) if best is not None else np.nan,
            "best_cluster_n_cells": int(best.n_cells) if best is not None else 0,
            "best_cluster_n_marker_nk": int(best.n_marker_defined_nk) if best is not None else 0,
            "nk_purity_pct": float(best.nk_purity_pct) if best is not None else 0.0,
            "marker_nk_recall_pct": float(best.marker_nk_recall_pct) if best is not None else 0.0,
            "nk_f1": float(best.nk_f1) if best is not None else 0.0,
            "best_cluster_n_samples": int(best.n_samples) if best is not None else 0,
            "best_cluster_largest_sample_pct": float(best.largest_sample_pct) if best is not None else 100.0,
            "sample_mixing_pass": passes,
            "same_sample_neighbor_weight_all_pct": float(np.mean(same_pct) * 100),
            "same_sample_neighbor_weight_marker_nk_pct": (
                float(np.mean(same_pct[selected_nk]) * 100) if selected_nk.any() else np.nan
            ),
            "marker_nk_sample_entropy_norm": (
                float(-(pd.Series(sample[selected_nk]).value_counts(normalize=True).pipe(
                    lambda p: (p * np.log(p)).sum())) / np.log(n_samples_total))
                if selected_nk.any() else np.nan
            ),
        })
        print(space, "最佳 NK 富集簇", summary[-1]["best_nk_cluster"],
              "纯度", f"{summary[-1]['nk_purity_pct']:.2f}%",
              "召回", f"{summary[-1]['marker_nk_recall_pct']:.2f}%",
              "样本数/最大样本占比", summary[-1]["best_cluster_n_samples"],
              f"{summary[-1]['best_cluster_largest_sample_pct']:.2f}%",
              "同样本邻居权重", f"{summary[-1]['same_sample_neighbor_weight_marker_nk_pct']:.2f}%")

    cluster_detail = pd.DataFrame(cluster_rows)
    return pd.DataFrame(summary), cluster_detail


def decide_space(summary: pd.DataFrame) -> tuple[str | None, str]:
    """先排除单样本占比至少 90% 的 NK 簇，再按标记纯度选空间。"""
    candidates = summary.loc[summary.sample_mixing_pass].copy()
    if candidates.empty:
        return None, "两种空间的候选 NK 簇均未通过样本混合检查（至少 2 个样本且最大样本占比 <90%）。"
    candidates = candidates.sort_values(
        ["nk_purity_pct", "nk_f1", "marker_nk_recall_pct"],
        ascending=False,
        kind="mergesort",
    )
    if len(candidates) > 1:
        first, second = candidates.iloc[0], candidates.iloc[1]
        if np.allclose(
            [first.nk_purity_pct, first.nk_f1, first.marker_nk_recall_pct],
            [second.nk_purity_pct, second.nk_f1, second.marker_nk_recall_pct],
            rtol=0,
            atol=1e-10,
        ):
            return None, "两种空间通过样本混合检查且纯度、F1、召回完全并列，未自动选边。"
    winner = str(candidates.iloc[0].space)
    return winner, f"{winner} 通过样本混合检查，并具有更高的标记定义 NK 簇纯度。"


def plot_space_comparison(adata, figure_path: Path) -> None:
    """同图展示两套 UMAP 的原簇、标记定义 NK 与样本分布。"""
    fig, axes = plt.subplots(2, 3, figsize=(15, 9), constrained_layout=True)
    original = adata.obs["original_cluster"].astype(str).to_numpy()
    sample_codes, sample_names = pd.factorize(adata.obs["Sample"].astype(str), sort=True)
    nk = adata.obs["nk_marker_defined"].to_numpy(dtype=bool)
    for row, space in enumerate(("uncorrected", "harmony")):
        coordinates = adata.obsm[f"X_umap_tnk_{space}"]
        labels = adata.obs[f"leiden_tnk_{space}_r0p8"].astype(str).to_numpy()
        axes[row, 0].scatter(coordinates[:, 0], coordinates[:, 1], c=pd.Categorical(original).codes,
                             s=2, alpha=0.55, cmap="tab10", rasterized=True)
        axes[row, 0].set_title(f"{space} · original clusters 0/1/3/9")
        axes[row, 1].scatter(coordinates[:, 0], coordinates[:, 1], c=pd.Categorical(labels).codes,
                             s=2, alpha=0.55, cmap="tab20", rasterized=True)
        axes[row, 1].scatter(coordinates[nk, 0], coordinates[nk, 1], s=5,
                             facecolors="none", edgecolors="#111827", linewidths=0.25,
                             rasterized=True)
        axes[row, 1].set_title(f"{space} · Leiden 0.8, outlined cells meet NK marker definition")
        axes[row, 2].scatter(coordinates[:, 0], coordinates[:, 1], c=sample_codes,
                             s=2, alpha=0.55, cmap="turbo", rasterized=True)
        axes[row, 2].set_title(f"{space} · sample ID ({len(sample_names)} samples)")
        for axis in axes[row]:
            axis.set_xticks([])
            axis.set_yticks([])
            axis.set_xlabel("UMAP1")
            axis.set_ylabel("UMAP2")
    fig.savefig(figure_path, dpi=250, bbox_inches="tight")
    plt.close(fig)
    print("Harmony/未校正对照图", figure_path)


def plot_resolution_comparison(adata, space: str, figure_dir: Path) -> Path:
    """用共享 UMAP 坐标并排展示三档 Leiden 分区。"""
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.8), constrained_layout=True)
    coordinates = adata.obsm[f"X_umap_tnk_{space}"]
    for axis, resolution in zip(axes, LEIDEN_RESOLUTIONS, strict=True):
        resolution_tag = str(resolution).replace(".", "p")
        key = f"leiden_tnk_{space}_r{resolution_tag}"
        labels = adata.obs[key].astype(str)
        points = axis.scatter(coordinates[:, 0], coordinates[:, 1], c=pd.Categorical(labels).codes,
                              cmap="tab20", s=2, alpha=0.65, rasterized=True)
        axis.set_title(f"{space} · Leiden {resolution:.1f} · {labels.nunique()} clusters")
        axis.set_xticks([])
        axis.set_yticks([])
    target = figure_dir / f"08_tnk_umap_resolutions_{space}.png"
    fig.savefig(target, dpi=250, bbox_inches="tight")
    plt.close(fig)
    print("三档 Leiden UMAP", target)
    return target


def composition_for_partition(adata, key: str, space: str, sample_meta: pd.DataFrame,
                              pairs: pd.DataFrame):
    """按样本内比例做零替换 CLR 和 10 对双侧配对 Wilcoxon。"""
    sample_index = sample_meta.index.astype(str)
    cluster_labels = sorted(adata.obs[key].astype(str).unique(), key=lambda value: int(value))
    counts = pd.crosstab(adata.obs["Sample"].astype(str), adata.obs[key].astype(str))
    counts = counts.reindex(index=sample_index, columns=cluster_labels, fill_value=0).astype(int)
    denominators = counts.sum(axis=1)
    valid_pairs = pairs[["patient", "normal", "tumor"]].copy()
    assert valid_pairs.patient.nunique() == 10 and valid_pairs.shape[0] == 10
    assert sample_meta.loc[valid_pairs.normal, "origin"].eq("nLung").all()
    assert sample_meta.loc[valid_pairs.tumor, "origin"].eq("tLung").all()
    for sample in pd.concat([valid_pairs.normal, valid_pairs.tumor]):
        if sample not in counts.index or denominators.at[sample] <= 0:
            raise AssertionError(f"配对样本 {sample} 在 T/NK 子集中无细胞")
    observed_per_sample = adata.obs["Sample"].astype(str).value_counts().sort_index()
    np.testing.assert_array_equal(
        counts.sum(axis=1).reindex(observed_per_sample.index).to_numpy(),
        observed_per_sample.to_numpy(),
    )
    active = counts.loc[denominators.gt(0)]
    raw = active.div(active.sum(axis=1), axis=0)
    zero = raw.eq(0)
    n_zero = zero.sum(axis=1)
    delta = raw.mask(zero).min(axis=1).div(2).where(n_zero.gt(0), 0.0)
    scale = 1 - n_zero * delta
    if scale.le(0).any():
        raise ValueError("T/NK 组成零值替换后的剩余质量非正")
    replaced = raw.mul(scale, axis=0).add(zero.mul(delta, axis=0))
    clr = np.log(replaced).sub(np.log(replaced).mean(axis=1), axis=0)
    np.testing.assert_allclose(raw.sum(axis=1), 1, atol=1e-12, rtol=0)
    np.testing.assert_allclose(replaced.sum(axis=1), 1, atol=1e-12, rtol=0)
    np.testing.assert_allclose(clr.sum(axis=1), 0, atol=1e-10, rtol=0)
    assert active.shape[0] >= 20
    print(space, key, "比例闭合最大误差", float((raw.sum(axis=1) - 1).abs().max()),
          "CLR 行和最大绝对值", float(clr.sum(axis=1).abs().max()),
          "样本数", active.shape[0], "配对数", valid_pairs.shape[0])

    long_counts = counts.rename_axis("sample").stack(future_stack=True).rename("count").reset_index()
    long_counts.columns = ["sample", "cluster", "count"]
    long_counts["space"] = space
    long_counts["resolution_key"] = key
    long_counts["denominator"] = long_counts["sample"].map(denominators)
    long_counts["proportion"] = [raw.at[s, c] if s in raw.index else np.nan
                                  for s, c in zip(long_counts["sample"], long_counts["cluster"], strict=True)]
    long_counts["clr"] = [clr.at[s, c] if s in clr.index else np.nan
                           for s, c in zip(long_counts["sample"], long_counts["cluster"], strict=True)]

    results = []
    for cluster in cluster_labels:
        differences = np.array([
            clr.at[row.tumor, cluster] - clr.at[row.normal, cluster]
            for row in valid_pairs.itertuples(index=False)
        ], dtype=float)
        if np.allclose(differences, 0, atol=0, rtol=0):
            statistic, pvalue = 0.0, 1.0
        else:
            test = wilcoxon(differences, alternative="two-sided", zero_method="wilcox", method="exact")
            statistic, pvalue = float(test.statistic), float(test.pvalue)
        normal_prop = np.array([raw.at[s, cluster] for s in valid_pairs.normal])
        tumor_prop = np.array([raw.at[s, cluster] for s in valid_pairs.tumor])
        results.append({
            "space": space,
            "resolution_key": key,
            "cluster": int(cluster),
            "n_pairs": int(len(differences)),
            "n_samples_used": int(2 * len(differences)),
            "normal_median_pct": float(np.median(normal_prop) * 100),
            "tumor_median_pct": float(np.median(tumor_prop) * 100),
            "median_delta_clr_tumor_minus_normal": float(np.median(differences)),
            "n_pairs_positive_clr": int((differences > 0).sum()),
            "wilcoxon_w": statistic,
            "p_value": pvalue,
        })
    result_frame = pd.DataFrame(results)
    result_frame["q_bh"] = multipletests(result_frame.p_value, method="fdr_bh")[1]
    result_frame["bh_family_size"] = len(cluster_labels)
    return long_counts, result_frame


def top_markers_and_plots(adata, space: str, resolution: float, key: str,
                          table_dir: Path, figure_dir: Path) -> pd.DataFrame:
    """输出每簇 Wilcoxon Top 20，并画 UMAP 和 marker dotplot。"""
    marker_key = f"tnk_markers_{space}_r{str(resolution).replace('.', 'p')}"
    sc.tl.rank_genes_groups(
        adata,
        groupby=key,
        method="wilcoxon",
        key_added=marker_key,
        use_raw=False,
        n_genes=20,
        pts=True,
        tie_correct=True,
    )
    marker_frames = []
    for cluster in sorted(adata.obs[key].astype(str).unique(), key=lambda value: int(value)):
        frame = sc.get.rank_genes_groups_df(adata, group=cluster, key=marker_key)
        frame.insert(0, "rank", np.arange(1, len(frame) + 1))
        frame.insert(0, "cluster", int(cluster))
        frame.insert(0, "resolution", resolution)
        frame.insert(0, "space", space)
        marker_frames.append(frame)
    markers = pd.concat(marker_frames, ignore_index=True)
    markers.to_csv(table_dir / "08_markers_top20.csv", mode="a", index=False,
                   header=not (table_dir / "08_markers_top20.csv").exists(), float_format="%.8g")
    print(space, f"Leiden {resolution:.1f}", "Top20 标记组合", len(markers), "行")

    umap = adata.obsm[f"X_umap_tnk_{space}"]
    fig, ax = plt.subplots(figsize=(8.5, 7.2), constrained_layout=True)
    cluster_codes = pd.Categorical(adata.obs[key].astype(str)).codes
    points = ax.scatter(umap[:, 0], umap[:, 1], c=cluster_codes, cmap="tab20",
                        s=2, alpha=0.65, rasterized=True)
    ax.set(title=f"T/NK {space} Leiden {resolution:.1f}", xlabel="UMAP1", ylabel="UMAP2")
    ax.set_xticks([])
    ax.set_yticks([])
    fig.colorbar(points, ax=ax, label="Leiden cluster", shrink=0.7)
    fig.savefig(figure_dir / f"08_tnk_umap_{space}_r{str(resolution).replace('.', 'p')}.png",
                dpi=250, bbox_inches="tight")
    plt.close(fig)

    genes = [gene for gene in DOTPLOT_MARKERS if gene in adata.var_names]
    positions = [int(adata.var_names.get_loc(gene)) for gene in genes]
    groups = sorted(adata.obs[key].astype(str).unique(), key=lambda value: int(value))
    means = np.zeros((len(groups), len(genes)), dtype=float)
    detected_pct = np.zeros_like(means)
    for i, cluster in enumerate(groups):
        block = adata.X[adata.obs[key].astype(str).to_numpy() == cluster, :][:, positions]
        means[i] = np.asarray(block.mean(axis=0)).reshape(-1)
        if sparse.issparse(block):
            detected_pct[i] = np.asarray((block > 0).mean(axis=0)).reshape(-1) * 100
        else:
            detected_pct[i] = (np.asarray(block) > 0).mean(axis=0) * 100
    minimum = means.min(axis=0)
    span = means.max(axis=0) - minimum
    scaled = np.divide(means - minimum, span, out=np.zeros_like(means), where=span > 0)
    fig_width = max(12, len(genes) * 0.38)
    fig_height = max(6, len(groups) * 0.27)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height), constrained_layout=True)
    x, y = np.meshgrid(np.arange(len(genes)), np.arange(len(groups)))
    dots = ax.scatter(x.ravel(), y.ravel(), s=(detected_pct * 1.7).ravel(),
                      c=scaled.ravel(), cmap="Reds", vmin=0, vmax=1, edgecolors="none")
    ax.set_xticks(np.arange(len(genes)), genes, rotation=90)
    ax.set_yticks(np.arange(len(groups)), groups)
    ax.set_xlabel("Marker gene")
    ax.set_ylabel("Leiden cluster")
    ax.set_title(f"T/NK markers · {space} · resolution {resolution:.1f}")
    fig.colorbar(dots, ax=ax, label="Mean log1p expression, scaled within gene", shrink=0.75)
    fig.savefig(figure_dir / f"08_tnk_dotplot_{space}_r{str(resolution).replace('.', 'p')}.png",
                dpi=220, bbox_inches="tight")
    plt.close(fig)
    return markers


def evaluate_resolutions(adata, space: str | None, sample_meta: pd.DataFrame,
                         pairs: pd.DataFrame, table_dir: Path, figure_dir: Path):
    """在通过筛查的空间试三档；并列或不通过时两套空间都保留结果。"""
    spaces = [space] if space is not None else ["uncorrected", "harmony"]
    table_dir.joinpath("08_markers_top20.csv").unlink(missing_ok=True)
    summaries, marker_outputs, destinations, compositions, sample_rows = [], [], [], [], []

    for selected_space in spaces:
        graph_key = f"tnk_neighbors_{selected_space}"
        for resolution in LEIDEN_RESOLUTIONS:
            resolution_tag = str(resolution).replace(".", "p")
            key = f"leiden_tnk_{selected_space}_r{resolution_tag}"
            if resolution == 0.8 and key not in adata.obs:
                key = f"leiden_tnk_{selected_space}_r0p8"
            elif resolution != 0.8:
                leiden_partition(adata, graph_key, resolution, key)
            sizes = adata.obs[key].value_counts().sort_index(key=lambda index: index.astype(int))
            print(selected_space, f"resolution {resolution:.1f}", "各簇大小", sizes.to_dict())
            summaries.append({"space": selected_space, "resolution": resolution,
                              "n_clusters": int(sizes.size), "n_cells": int(sizes.sum()),
                              "min_cells": int(sizes.min()), "median_cells": float(sizes.median()),
                              "max_cells": int(sizes.max())})
            assert int(sizes.sum()) == adata.n_obs and sizes.min() > 0

            original3 = adata.obs["original_cluster"].eq(3).to_numpy()
            cd3d = adata.obs["cd3d_detected"].to_numpy(dtype=bool)
            marker_nk = adata.obs["nk_marker_defined"].to_numpy(dtype=bool)
            labels = adata.obs[key].astype(str).to_numpy()
            for cluster in sorted(pd.unique(labels), key=lambda value: int(value)):
                in_cluster = labels == cluster
                n_original3 = int((in_cluster & original3).sum())
                cluster_size = int(in_cluster.sum())
                destinations.append({
                    "space": selected_space,
                    "resolution": resolution,
                    "cluster": int(cluster),
                    "cluster_n_cells": cluster_size,
                    "original_cluster3_n": n_original3,
                    "pct_of_original_cluster3": 100 * n_original3 / int(original3.sum()),
                    "pct_of_subcluster": 100 * n_original3 / cluster_size,
                    "original_cluster3_cd3d_detected_n": int((in_cluster & original3 & cd3d).sum()),
                    "original_cluster3_cd3d_detection_pct": (
                        100 * (in_cluster & original3 & cd3d).sum() / n_original3 if n_original3 else np.nan
                    ),
                    "original_cluster3_marker_nk_n": int((in_cluster & original3 & marker_nk).sum()),
                    "original_cluster3_marker_nk_pct": (
                        100 * (in_cluster & original3 & marker_nk).sum() / n_original3 if n_original3 else np.nan
                    ),
                })
            assert sum(row["original_cluster3_n"] for row in destinations
                       if row["space"] == selected_space and row["resolution"] == resolution) == int(original3.sum())

            long_counts, comp = composition_for_partition(adata, key, selected_space, sample_meta, pairs)
            sample_rows.append(long_counts)
            compositions.append(comp)
            markers = top_markers_and_plots(adata, selected_space, resolution, key, table_dir, figure_dir)
            marker_outputs.append(markers)

        # 三档共享该空间同一 UMAP，只改变颜色分区。
        plot_resolution_comparison(adata, selected_space, figure_dir)

    resolution_summary = pd.DataFrame(summaries)
    destination_frame = pd.DataFrame(destinations)
    composition_frame = pd.concat(compositions, ignore_index=True)
    sample_frame = pd.concat(sample_rows, ignore_index=True)
    resolution_summary.to_csv(table_dir / "08_resolution_summary.csv", index=False, float_format="%.8g")
    destination_frame.to_csv(table_dir / "08_original_cluster3_destinations.csv", index=False,
                             float_format="%.8g")
    composition_frame.to_csv(table_dir / "08_composition_paired_clr.csv", index=False,
                             float_format="%.10g")
    sample_frame.to_csv(table_dir / "08_sample_composition.csv", index=False, float_format="%.10g")
    return resolution_summary, destination_frame, composition_frame, sample_frame


def render_space_decision(summary: pd.DataFrame, decision: str, target: Path) -> None:
    """写出可复核的空间选择记录和比较图。"""
    lines = [
        "# 任务 8：T/NK 子集 Harmony 对照记录",
        "",
        "NK 标记定义为 FGFBP2、KLRD1、GNLY 中至少检出 2 个且 CD3D 未检出。",
        "以 Leiden 0.8 中纯度最高的 NK 候选簇汇总标记纯度和召回。",
        "样本混合检查采用项目任务 5 已用的 90% 单样本阈值，候选簇至少覆盖 2 个样本且任一样本占比低于 90%。",
        "通过该检查的空间按候选 NK 簇纯度优先、F1 和召回依次打破平局。",
        "",
        f"判定：{decision}",
        "",
        "| 空间 | 簇数 | 候选 NK 数 | NK 簇 | 纯度（%） | 召回（%） | F1 | 簇内样本数 | 最大样本占比（%） | 同样本邻居权重（NK，%） | 通过样本混合检查 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for row in summary.itertuples(index=False):
        lines.append(
            f"| {row.space} | {row.n_leiden_clusters_r0p8} | {row.n_marker_defined_nk} | "
            f"{row.best_nk_cluster} | {row.nk_purity_pct:.2f} | {row.marker_nk_recall_pct:.2f} | "
            f"{row.nk_f1:.4f} | {row.best_cluster_n_samples} | "
            f"{row.best_cluster_largest_sample_pct:.2f} | "
            f"{row.same_sample_neighbor_weight_marker_nk_pct:.2f} | {row.sample_mixing_pass} |"
        )
    lines.extend([
        "",
        "该判定只选择供后续亚聚类比较的计算空间，不为任何亚簇指定生物学名称。",
        "若两套空间均未通过样本混合检查或指标完全并列，Notebook 会保留两套空间各自的三档结果供复核。",
        "",
    ])
    target.write_text("\n".join(lines), encoding="utf-8")


MAIN_KEY = "leiden_tnk_uncorrected_r0p8"
LABEL_KEY = "tnk_subtype_r0p8"
INCLUDED_KEY = "tnk_composition_included"


def apply_reviewed_labels(adata, root: Path) -> None:
    """仅向定版的未校正 0.8 分区写入标签，保留极小簇的细胞和编号。"""
    table = pd.read_csv(paths(root)["tables"] / "08_subcluster_annotations.csv",
                        dtype={"cluster": str}).set_index("cluster")
    ids = adata.obs[MAIN_KEY].astype(str)
    decision = adata.uns["tnk_decision"]
    assert decision["selected_space"] == "uncorrected"
    assert table.index.is_unique and table.label.notna().all() and table.label.is_unique
    sizes = ids.value_counts()
    assert set(sizes.index) == set(table.index)
    np.testing.assert_array_equal(sizes.reindex(table.index), table.n_cells)
    adata.obs[LABEL_KEY] = pd.Categorical(ids.map(table.label), categories=table.label.tolist())
    adata.obs[INCLUDED_KEY] = ids.ne("12")
    assert adata.obs[LABEL_KEY].notna().all() and adata.obs[INCLUDED_KEY].sum() == 39_854
    decision.update(annotation_mapping=table.label.to_dict(), annotation_partition=MAIN_KEY,
                    annotation_column=LABEL_KEY, composition_mask=INCLUDED_KEY,
                    primary_resolution=0.8, sensitivity_resolution=1.0)


def save_analysis(adata, root: Path, space_summary: pd.DataFrame, cluster_detail: pd.DataFrame,
                  selected_space: str | None, decision: str) -> None:
    """保存本地 h5ad 和校正空间表。"""
    file_paths = paths(root)
    space_summary.to_csv(file_paths["tables"] / "08_space_comparison.csv", index=False,
                         float_format="%.8g")
    cluster_detail.to_csv(file_paths["tables"] / "08_space_cluster_diagnostics.csv", index=False,
                          float_format="%.8g")
    adata.uns["tnk_decision"] = {
        "selected_space": selected_space or "",
        "decision": decision,
        "nk_definition": "at least 2 of FGFBP2/KLRD1/GNLY detected and CD3D undetected",
        "sample_mixing_rule": "candidate cluster has at least 2 samples and largest sample <90%",
        "resolution_grid": np.array(LEIDEN_RESOLUTIONS, dtype=float),
        "pca_components_computed": PCA_COMPONENTS,
        "pca_components_used_for_neighbors": N_PCS,
    }
    if selected_space == "uncorrected":
        apply_reviewed_labels(adata, root)
    save_adata(adata, file_paths["adata"])
