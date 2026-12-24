"""从任务 8 已保存的分区提取注释证据，复算排除七个细胞后的配对组成。"""

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from tnk_subcluster import composition_for_partition, marker_detection, paths


ROOT = Path(__file__).resolve().parents[1]
FILES = paths(ROOT)
TABLES = FILES["tables"]
MAIN = "leiden_tnk_uncorrected_r0p8"
SENSITIVITY = "leiden_tnk_uncorrected_r1p0"
PANEL = """CD3D CD4 CD8A CD8B IL7R CCR7 SELL TCF7 S100A4 GZMK ZNF683 ITGA1
ITGAE CD69 LAG3 PDCD1 HAVCR2 TOX FOXP3 IL2RA CXCL13 CXCR6 CXCR5 BCL6 ICOS
FCGR3A KLRD1 FGFBP2 GNLY TRDC KIT NCR2 TNFRSF18 KIR3DL2 IGHG1 IGHA1 JCHAIN
MZB1 MS4A1 CD79A""".split()


def review(obj=None):
    sample_meta = pd.read_csv(FILES["samples"]).set_index("sample")
    pairs = pd.read_csv(FILES["pairs"])
    if obj is None:
        obj = ad.read_h5ad(FILES["adata"])
    obs = obj.obs
    assert obs.index.is_unique and obs.shape[0] == 39861
    cluster = obs[MAIN].astype(int)
    rare = cluster.eq(12)
    assert rare.sum() == 7
    assert rare.equals(obs[SENSITIVITY].astype(int).eq(16))
    assert np.array_equal(~rare, obs["tnk_composition_included"])
    print("七细胞簇的样本构成", obs.loc[rare, "Sample"].astype(str).value_counts().to_dict())
    print("同七个条码在 1.0 的去向", obs.loc[rare, SENSITIVITY].astype(str).value_counts().to_dict())
    retained = obj[~rare]
    assert retained.n_obs == 39854

    # 核对原报表后，复用同一函数在两个分辨率上以相同细胞集重新闭合、替零、检验。
    baseline = pd.read_csv(TABLES / "08_composition_paired_clr.csv")
    columns = ["median_delta_clr_tumor_minus_normal", "wilcoxon_w", "p_value", "q_bh"]
    results = []
    for key in (MAIN, SENSITIVITY):
        _, full = composition_for_partition(obj, key, "uncorrected", sample_meta, pairs)
        previous = baseline.loc[baseline.resolution_key.eq(key)].sort_values("cluster")
        np.testing.assert_array_equal(full.cluster, previous.cluster)
        np.testing.assert_allclose(full[columns], previous[columns], rtol=1e-8, atol=1e-10)
        counts, restricted = composition_for_partition(retained, key, "uncorrected", sample_meta, pairs)
        assert counts["count"].sum() == 39854 and counts["sample"].nunique() == 26
        assert restricted.n_pairs.eq(10).all()
        restricted["n_tnk_included"] = retained.n_obs
        results.append(restricted)
        print(key, "排除后 BH 家族", len(restricted), "q<0.05 簇", restricted.loc[restricted.q_bh.lt(.05), "cluster"].tolist())
    pd.concat(results).to_csv(TABLES / "08_paired_clr_excluding_7.csv", index=False, float_format="%.10g")

    # 证据只用原始计数是否大于零。单基因检出、同细胞共检出与原簇来源分开列出。
    positions = obj.var_names.get_indexer(PANEL)
    assert (positions >= 0).all(), [gene for gene, position in zip(PANEL, positions) if position < 0]
    expr = pd.DataFrame(marker_detection(obj.layers["counts"], positions), index=obs.index, columns=PANEL)
    expr["CXCL13_and_CXCR6"] = expr.CXCL13 & expr.CXCR6
    expr["CD4_and_CXCL13_and_CXCR6"] = expr.CD4 & expr.CXCL13 & expr.CXCR6
    expr["CD8B_and_LAG3"] = expr.CD8B & expr.LAG3
    evidence = []
    for resolution, labels in [(0.8, cluster), (1.0, obs[SENSITIVITY].astype(int))]:
        for group, barcodes in labels.groupby(labels).groups.items():
            cells = obs.loc[barcodes]
            origins = cells.original_cluster.astype(int).value_counts()
            samples = cells.Sample.astype(str).value_counts()
            row = dict(resolution=resolution, cluster=group, n_cells=len(cells), n_samples=len(samples),
                       largest_sample=samples.index[0], largest_sample_n=samples.iloc[0])
            row.update({f"orig_{c}_n": int(origins.get(c, 0)) for c in (0, 1, 3, 9)})
            row.update({f"{g}_n": int(v) for g, v in expr.loc[barcodes].sum().items()})
            evidence.append(row)
    pd.DataFrame(evidence).to_csv(TABLES / "08_annotation_detection_counts.csv", index=False)
    c14 = obs[SENSITIVITY].astype(int).eq(14)
    print("1.0 簇 14 的 0.8 来源", cluster[c14].value_counts().to_dict())
    print("1.0 簇 14 的任务 6 来源", obs.loc[c14, "original_cluster"].value_counts().to_dict())


if __name__ == "__main__":
    review()
