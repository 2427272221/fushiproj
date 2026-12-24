"""独立复核任务 8 的输出完整性、配对 CLR 检验与原簇 3 去向。"""

from pathlib import Path
import base64
import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
NOTEBOOK = ROOT / "notebooks/08_tnk_subcluster.ipynb"
ADATA = ROOT / "data/processed/adata_tnk.h5ad"
PAIR_FILE = TABLES / "07_patient_pairs.csv"


def verify_notebook() -> None:
    """核对 notebook 中全部代码单元均成功执行且没有错误输出。"""
    notebook = json.loads(NOTEBOOK.read_text(encoding="utf-8"))
    code_cells = [cell for cell in notebook["cells"] if cell["cell_type"] == "code"]
    assert code_cells and all(cell["execution_count"] is not None for cell in code_cells)
    for cell in code_cells:
        assert not any(output.get("output_type") == "error" for output in cell["outputs"])
    comparison_path = ROOT / "results/figures/08_harmony_vs_uncorrected.png"
    expected_image = base64.b64encode(comparison_path.read_bytes()).decode("ascii")
    matching_images = [
        output["data"]["image/png"]
        for cell in code_cells
        if "08_harmony_vs_uncorrected.png" in "".join(cell["source"])
        for output in cell["outputs"]
        if "image/png" in output.get("data", {})
    ]
    assert matching_images and matching_images[0] == expected_image
    print(f"Notebook 执行核验：{len(code_cells)} 个代码单元均成功，无错误输出")


def verify_object() -> None:
    """以只读 backed 模式检查本地子集对象形状和元数据。"""
    assert ADATA.exists(), f"缺少本地对象：{ADATA}"
    data = ad.read_h5ad(ADATA, backed="r")
    try:
        assert data.n_obs == 39_861 and data.n_vars == 29_634
        assert "counts" in data.layers and data.layers["counts"].shape == data.shape
        assert {"Sample", "Sample_Origin", "patient", "original_cluster"}.issubset(data.obs.columns)
        observed = data.obs["original_cluster"].astype(int).value_counts().sort_index().to_dict()
        expected = {0: 15_478, 1: 10_958, 3: 10_043, 9: 3_382}
        assert observed == expected
        assert data.obs["patient"].notna().all()
        assert int(data.var["highly_variable_tnk"].sum()) == 2000
        assert data.obsm["X_pca_tnk"].shape == (data.n_obs, 50)
        assert data.obsm["X_pca_harmony_tnk"].shape == (data.n_obs, 20)
        graph = data.uns["tnk_neighbors_uncorrected"]["params"]
        assert graph["n_pcs"] == 20 and graph["n_neighbors"] == 15
        assert data.uns["tnk_decision"]["selected_space"] == "uncorrected"
        mapping = pd.read_csv(TABLES / "08_subcluster_annotations.csv",
                              dtype={"cluster": str}).set_index("cluster")
        ids = data.obs["leiden_tnk_uncorrected_r0p8"].astype(str)
        ids_1 = data.obs["leiden_tnk_uncorrected_r1p0"].astype(str)
        assert mapping.label.to_dict() == data.uns["tnk_decision"]["annotation_mapping"]
        assert mapping.loc["10", "label"] == "先天淋巴细胞样（ILC/γδ T 候选）"
        np.testing.assert_array_equal(ids.map(mapping.label), data.obs["tnk_subtype_r0p8"].astype(str))
        np.testing.assert_array_equal(ids.value_counts().reindex(mapping.index), mapping.n_cells)
        keep = data.obs["tnk_composition_included"]
        assert keep.sum() == 39854 and ids.eq("12").equals(~keep) and ids_1.eq("16").equals(~keep)
        assert int(ids_1.eq("14").sum()) == 810 and int((ids_1.eq("14") & ids.eq("8")).sum()) == 737
        c10 = ids.eq("10").to_numpy()
        assert data.obs.loc[c10, "Sample"].nunique() == 24
        genes = ["TRDC", "CD3D", "KIT", "NCR2", "TNFRSF18"]
        pos = data.var_names.get_indexer(genes)
        assert (pos >= 0).all()
        detected = np.asarray((data.layers["counts"][c10][:, pos] > 0).sum(axis=0)).ravel()
        np.testing.assert_array_equal(detected, [106, 14, 22, 5, 162])
        evidence = pd.read_csv(TABLES / "08_annotation_detection_counts.csv")
        row = evidence.loc[evidence.resolution.eq(0.8) & evidence.cluster.eq(10)].iloc[0]
        np.testing.assert_array_equal(detected, row[[g + "_n" for g in genes]].astype(int))
        print("定版标签逐细胞一致，13 簇、39,861 个标签，组成纳入 39,854 个细胞")
        print("AnnData 回读：", data.shape, "四簇计数", observed, "counts 层存在")
    finally:
        data.file.close()


def verify_markers() -> None:
    """确保每个空间、分辨率和簇都有恰好 20 个 marker。"""
    markers = pd.read_csv(TABLES / "08_markers_top20.csv")
    counts = markers.groupby(["space", "resolution", "cluster"], observed=True).size()
    assert len(counts) == 40 and counts.eq(20).all()
    assert set(markers["space"]) == {"uncorrected"}
    assert set(markers["resolution"].astype(float)) == {0.6, 0.8, 1.0}
    print(f"Marker 表：{len(markers)} 行，{len(counts)} 个簇组合各有 20 个基因")


def verify_cluster3_destinations() -> None:
    """核对每档原簇 3 去向合计和簇内 CD3D 检出率。"""
    destinations = pd.read_csv(TABLES / "08_original_cluster3_destinations.csv")
    assert set(destinations["space"]) == {"uncorrected"}
    grouped = destinations.groupby(["space", "resolution"], observed=True)
    totals = grouped["original_cluster3_n"].sum()
    assert totals.eq(10_043).all()
    print("原簇 3 各档去向计数闭合至 10,043")
    for (space, resolution), frame in grouped:
        relevant = frame.loc[frame["original_cluster3_n"].gt(0)].sort_values(
            "pct_of_original_cluster3", ascending=False
        )
        columns = [
            "cluster",
            "original_cluster3_n",
            "pct_of_original_cluster3",
            "original_cluster3_cd3d_detection_pct",
            "original_cluster3_marker_nk_pct",
        ]
        print(space, f"resolution {resolution:.1f}")
        print(relevant[columns].to_string(index=False, float_format=lambda value: f"{value:.2f}"))


def verify_space_choice() -> None:
    """确认候选簇按纯度排序，且通过样本混合阈值。"""
    summary = pd.read_csv(TABLES / "08_space_comparison.csv").set_index("space")
    clusters = pd.read_csv(TABLES / "08_space_cluster_diagnostics.csv")
    for space, frame in clusters.groupby("space", sort=True):
        passing = frame.loc[
            frame["n_samples"].ge(2) & frame["largest_sample_pct"].lt(90)
        ]
        candidates = passing.loc[passing["n_marker_defined_nk"].gt(0)]
        best = candidates.sort_values(
            ["nk_purity_pct", "marker_nk_recall_pct", "nk_f1"],
            ascending=False,
            kind="mergesort",
        ).iloc[0]
        recorded = summary.loc[space]
        assert int(best["cluster"]) == int(recorded["best_nk_cluster"])
        assert np.isclose(best["nk_purity_pct"], recorded["nk_purity_pct"])
    assert summary["sample_mixing_pass"].astype(bool).all()
    assert summary["nk_purity_pct"].idxmax() == "uncorrected"
    print("空间选择核验：两种空间均通过样本混合检查，最高标记纯度来自 uncorrected")


def verify_composition() -> None:
    """从逐样本计数独立重建零替换 CLR、Wilcoxon 和 BH q 值。"""
    samples = pd.read_csv(TABLES / "08_sample_composition.csv")
    reported = pd.read_csv(TABLES / "08_composition_paired_clr.csv")
    pairs = pd.read_csv(PAIR_FILE)[["patient", "normal", "tumor"]]
    assert pairs.shape[0] == 10 and pairs["patient"].nunique() == 10
    assert set(reported["space"]) == {"uncorrected"}
    assert set(reported["resolution_key"].unique()) == {
        "leiden_tnk_uncorrected_r0p6",
        "leiden_tnk_uncorrected_r0p8",
        "leiden_tnk_uncorrected_r1p0",
    }
    key_fields = ["space", "resolution_key"]
    filtered = pd.read_csv(TABLES / "08_paired_clr_excluding_7.csv")
    checks = []
    for (_, resolution_key), frame in samples.groupby(key_fields, sort=True):
        checks.append((resolution_key, frame, reported, False))
        if resolution_key.endswith(("r0p8", "r1p0")):
            excluded_id = 12 if resolution_key.endswith("r0p8") else 16
            kept = frame.loc[frame.cluster.ne(excluded_id)].copy()
            kept["denominator"] = kept.groupby("sample")["count"].transform("sum")
            assert kept["count"].sum() == 39854
            checks.append((resolution_key, kept, filtered, True))
    for resolution_key, frame, reference, restricted in checks:
        count_matrix = frame.pivot(index="sample", columns="cluster", values="count").sort_index(axis=1)
        denominator = frame.groupby("sample")["denominator"].first().reindex(count_matrix.index)
        np.testing.assert_array_equal(count_matrix.sum(axis=1).to_numpy(), denominator.to_numpy())
        raw = count_matrix.div(denominator, axis=0)
        np.testing.assert_allclose(raw.sum(axis=1), 1.0, rtol=0, atol=1e-12)
        zeros = raw.eq(0)
        n_zero = zeros.sum(axis=1)
        delta = raw.mask(zeros).min(axis=1).div(2).where(n_zero.gt(0), 0.0)
        adjusted = raw.mul(1 - n_zero * delta, axis=0).add(zeros.mul(delta, axis=0))
        clr = np.log(adjusted).sub(np.log(adjusted).mean(axis=1), axis=0)
        np.testing.assert_allclose(adjusted.sum(axis=1), 1.0, rtol=0, atol=1e-12)
        np.testing.assert_allclose(clr.sum(axis=1), 0.0, rtol=0, atol=1e-10)
        assert set(pairs["normal"]).issubset(clr.index) and set(pairs["tumor"]).issubset(clr.index)

        recomputed = []
        for cluster in count_matrix.columns:
            differences = np.array([
                clr.at[row.tumor, cluster] - clr.at[row.normal, cluster]
                for row in pairs.itertuples(index=False)
            ])
            if np.allclose(differences, 0, atol=0, rtol=0):
                statistic, pvalue = 0.0, 1.0
            else:
                result = wilcoxon(
                    differences,
                    alternative="two-sided",
                    zero_method="wilcox",
                    method="exact",
                )
                statistic, pvalue = float(result.statistic), float(result.pvalue)
            recomputed.append({
                "cluster": int(cluster),
                "n_pairs": len(differences),
                "n_pairs_positive_clr": int((differences > 0).sum()),
                "normal_median_pct": float(100 * raw.loc[pairs.normal, cluster].median()),
                "tumor_median_pct": float(100 * raw.loc[pairs.tumor, cluster].median()),
                "median_delta_clr_tumor_minus_normal": float(np.median(differences)),
                "wilcoxon_w": statistic,
                "p_value": pvalue,
            })
        check = pd.DataFrame(recomputed)
        check["q_bh"] = multipletests(check["p_value"], method="fdr_bh")[1]
        stored = reference.loc[
            reference["resolution_key"].eq(resolution_key)
        ].sort_values("cluster").reset_index(drop=True)
        check = check.sort_values("cluster").reset_index(drop=True)
        assert stored["cluster"].astype(int).tolist() == check["cluster"].tolist()
        assert stored["n_pairs"].eq(10).all()
        assert stored.bh_family_size.eq(len(check)).all()
        for column in ("median_delta_clr_tumor_minus_normal", "wilcoxon_w", "p_value", "q_bh",
                       "normal_median_pct", "tumor_median_pct", "n_pairs_positive_clr"):
            np.testing.assert_allclose(
                stored[column].to_numpy(dtype=float),
                check[column].to_numpy(dtype=float),
                rtol=1e-8,
                atol=1e-10,
                err_msg=f"独立复算不一致：{resolution_key} / {column}",
            )
        significant = check.loc[check.q_bh.lt(0.05), ["cluster", "median_delta_clr_tumor_minus_normal", "q_bh"]]
        print(resolution_key, "定版分母" if restricted else "原分母",
              "10 对配对检验与 BH 复算通过，q<0.05 簇数", len(significant))
        print(significant.to_string(index=False, float_format=lambda value: f"{value:.4f}"))


def main() -> None:
    """执行全部输出核验。"""
    verify_notebook()
    verify_object()
    verify_markers()
    verify_space_choice()
    verify_cluster3_destinations()
    verify_composition()
    print("任务 8 输出独立复核全部通过")


if __name__ == "__main__":
    main()
