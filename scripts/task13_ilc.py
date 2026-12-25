"""任务 13B 及 13A 的单细胞核对。只读取既有分区，输出每簇或全队列的汇总。"""

from itertools import islice, permutations
from math import factorial
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from tnk_subcluster import composition_for_partition


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
MAIN = "leiden_tnk_uncorrected_r0p8"
SENS = "leiden_tnk_uncorrected_r1p0"
PANEL = """TRDC TRGC1 TRGC2 CD3D CD3E CD3G CD247 TRAC TRBC1 TRBC2 CD4 CD8A
IL7R KLRB1 KIT NCR2 TNFRSF18 RORC AHR IL23R IL1R1 IL22 IL17A CCR6 IL2RB
IFNG TBX21 EOMES NCAM1 KLRD1 KLRF1 FCGR3A KLRK1 NKG7 PRF1 GNLY GZMB
TYROBP ZBTB16 ID2 TCF7 GATA3 PTGDR2 IL1RL1 CD7 CD69 ZNF683 ADGRG3 TMIGD2
SPINK2 KRT81 KRT86 KRT8 KRT18 KRT19 EPCAM PTPRC
CXCL13 CXCR6 CXCR5 BCL6 ICOS PDCD1 FOXP3 CTLA4 IL2RA""".split()


def save(table, name):
    target = TABLES / f"13_{name}.csv"
    table.to_csv(target, index=False, float_format="%.10g")
    print(target.name, len(table), "行")


def marker_summary(counts, obs):
    """逐簇计算检出率、单 UMI 和同细胞共检出。other 为合并其余 12 簇。"""
    pos = counts.gt(0)
    cd3 = pos.CD3D | pos.CD3E | pos.CD3G
    trgc = pos.TRGC1 | pos.TRGC2
    epi = pos.EPCAM | pos.KRT8 | pos.KRT18 | pos.KRT19
    signal = pos.SPINK2 | pos.KRT81 | pos.KRT86
    joint = pd.DataFrame({
        "CD3D_or_E_or_G": cd3,
        "TRGC1_or_2": trgc,
        "TRDC_and_CD3D": pos.TRDC & pos.CD3D,
        "TRDC_and_CD3D_E_G_and_CD247": pos.TRDC & pos.CD3D & pos.CD3E & pos.CD3G & pos.CD247,
        "TRDC_and_CD3any": pos.TRDC & cd3,
        "TRDC_and_TRGCany": pos.TRDC & trgc,
        "TRDC_and_TRGCany_and_CD3any": pos.TRDC & trgc & cd3,
        "TRDC_without_CD3any_or_TRGCany": pos.TRDC & ~cd3 & ~trgc,
        "TRDC_and_IL7R_without_CD3any": pos.TRDC & pos.IL7R & ~cd3,
        "KIT_and_NCR2": pos.KIT & pos.NCR2,
        "KIT_and_IL7R": pos.KIT & pos.IL7R,
        "KIT_or_NCR2_without_CD3any": (pos.KIT | pos.NCR2) & ~cd3,
        "TBX21_and_IFNG": pos.TBX21 & pos.IFNG,
        "KRT81_or_KRT86": pos.KRT81 | pos.KRT86,
        "SPINK2_or_KRT81_or_KRT86": signal,
        "EPCAM_or_KRT8_or_KRT18_or_KRT19": epi,
        "signal_and_epi": signal & epi,
        "signal_and_PTPRC": signal & pos.PTPRC,
        "signal_and_TRDC": signal & pos.TRDC,
        "signal_and_IL7R": signal & pos.IL7R,
    })
    labels = obs[MAIN].astype(int)
    sample = obs.Sample.astype(str)
    rows, combinations = [], []
    groups = {str(c): labels.eq(c) for c in sorted(labels.unique())}
    groups["other"] = labels.ne(10)
    for group, mask in groups.items():
        sub = counts.loc[mask]
        detected = pos.loc[mask].sum()
        n_samples = sample[mask].nunique()
        by_sample = pos.loc[mask].groupby(sample[mask]).any().sum()
        rows.append(pd.DataFrame(dict(
            group=group, gene=detected.index, n_cells=len(sub),
            n_detected=detected, pct_detected=100 * detected / len(sub),
            n_single_umi=sub.eq(1).sum(), n_umi=sub.sum().astype(int),
            n_samples=n_samples, n_samples_detected=by_sample,
            median_cell_umi=obs.loc[mask, "total_counts"].median(),
        )))
        events = joint.loc[mask].sum()
        combinations.append(pd.DataFrame(dict(
            group=group, event=events.index, n_cells=len(sub),
            n_detected=events, pct_detected=100 * events / len(sub),
        )))
    markers = pd.concat(rows, ignore_index=True)
    combos = pd.concat(combinations, ignore_index=True)
    reference = pd.read_csv(TABLES / "08_annotation_detection_counts.csv")
    reference = reference[reference.resolution.eq(0.8)].set_index("cluster").sort_index()
    for gene in pos:
        if f"{gene}_n" in reference:
            values = markers.loc[markers.gene.eq(gene) & markers.group.ne("other"), "n_detected"]
            np.testing.assert_array_equal(values, reference[f"{gene}_n"])
    assert (markers.n_single_umi <= markers.n_detected).all()
    np.testing.assert_allclose(markers.n_detected / markers.n_cells * 100, markers.pct_detected)
    save(markers, "ilc_markers")
    save(combos, "ilc_joint")
    focus = "TRDC CD3D TRGC1 TRGC2 KIT NCR2 TNFRSF18 IL7R RORC TBX21 IFNG SPINK2 KRT81 KRT86".split()
    print(markers[markers.group.isin(["10", "other"]) & markers.gene.isin(focus)].to_string(index=False))
    print(combos[combos.group.eq("10")].to_string(index=False))


def paired_summary(obj, pairs):
    """复用任务 8 原函数，逐项核对定版结果，并在内存中保留同患者差值。"""
    meta = pd.read_csv(TABLES / "07_samples.csv").set_index("sample")
    previous = pd.read_csv(TABLES / "08_paired_clr_excluding_7.csv")
    keep = obj.obs["tnk_composition_included"].to_numpy(dtype=bool)
    assert keep.sum() == 39854
    np.testing.assert_array_equal(~keep, obj.obs[MAIN].astype(int).eq(12))
    np.testing.assert_array_equal(~keep, obj.obs[SENS].astype(int).eq(16))
    rows = []
    for key, target in [(MAIN, 10), (SENS, 14)]:
        counts, result = composition_for_partition(obj[keep], key, "uncorrected", meta, pairs)
        expected = previous.loc[previous.resolution_key.eq(key)].sort_values("cluster")
        columns = ["cluster", "normal_median_pct", "tumor_median_pct",
                   "median_delta_clr_tumor_minus_normal", "n_pairs_positive_clr",
                   "p_value", "q_bh", "bh_family_size"]
        np.testing.assert_allclose(result[columns], expected[columns], rtol=1e-8, atol=1e-10)
        subset = counts.loc[counts.cluster.astype(int).eq(target)].set_index("sample")
        row = result.set_index("cluster").loc[target].to_dict()
        row.update(cluster=target, n_cells=subset["count"].sum(),
                   n_samples_nonzero=subset["count"].gt(0).sum(),
                   largest_sample_n=subset["count"].max(), n_tnk_included=keep.sum())
        for side in ("normal", "tumor"):
            x = subset.loc[pairs[side], "count"]
            row[f"{side}_n_cells"] = x.sum()
            row[f"{side}_median_cells"] = x.median()
            row[f"{side}_n_zero"] = x.eq(0).sum()
            row[f"{side}_n_under_5"] = x.lt(5).sum()
        differences = subset.loc[pairs.tumor, "clr"].to_numpy() - subset.loc[pairs.normal, "clr"].to_numpy()
        assert (differences > 0).sum() == row["n_pairs_positive_clr"] == 9
        np.testing.assert_allclose(np.median(differences), row["median_delta_clr_tumor_minus_normal"])
        rows.append(row)
    summary = pd.DataFrame(rows)
    save(summary, "ilc_paired")
    print(summary.to_string(index=False))
    return differences  # 最后一组为 1.0 簇 14


def exact_spearman(x, y):
    """枚举 10! 个配对标签排列。两倍中心秩为整数，避免尾概率的浮点边界误差。"""
    assert len(x) == len(y) == 10
    a, b = [(2 * rankdata(v) - len(v) - 1).astype(int) for v in (x, y)]
    observed = abs(a @ b)
    rho = float(spearmanr(x, y).statistic)
    np.testing.assert_allclose(rho, (a @ b) / np.sqrt((a @ a) * (b @ b)))
    iterator = permutations(b.tolist())
    total = extreme = 0
    while chunk := list(islice(iterator, 20000)):
        total += len(chunk)
        extreme += np.count_nonzero(np.abs(np.asarray(chunk) @ a) >= observed)
    assert total == factorial(len(x))
    return rho, extreme / total, total


def cxcl13_summary(counts, obs, pairs, delta):
    """只评估同患者两种单细胞构成变化的相关性，不与外部空间切片配对。"""
    mask = obs[SENS].astype(int).eq(14)
    pos = counts.loc[mask].gt(0)
    genes = "CD4 CXCL13 CXCR6 CXCR5 BCL6 ICOS PDCD1 FOXP3".split()
    row = dict(resolution=1.0, cluster=14, n_cells=len(pos),
               n_samples=obs.loc[mask, "Sample"].nunique(),
               largest_sample_n=obs.loc[mask, "Sample"].value_counts().max(),
               n_in_r08_treg=obs.loc[mask, MAIN].astype(int).eq(8).sum())
    for gene in genes:
        row[f"{gene}_n"] = pos[gene].sum()
    row["CD4_and_CXCL13_n"] = (pos.CD4 & pos.CXCL13).sum()
    row["CXCL13_and_CXCR6_n"] = (pos.CXCL13 & pos.CXCR6).sum()
    row["CD4_and_CXCL13_and_CXCR6_n"] = (pos.CD4 & pos.CXCL13 & pos.CXCR6).sum()
    reference = pd.read_csv(TABLES / "08_annotation_detection_counts.csv")
    ref = reference.loc[reference.resolution.eq(1.0) & reference.cluster.eq(14)].squeeze()
    assert all(row[k] == ref[k] for k in row.keys() & set(ref.index))
    assert len(pos) == 810 and row["CXCL13_n"] == 370 and row["n_in_r08_treg"] == 737
    broad = pd.read_csv(TABLES / "07_pair_differences.csv")
    b = broad[broad.level.eq("broad") & broad.clusters.eq("7+15")]
    keys = ["patient", "normal", "tumor"]
    paired = pairs[keys].merge(b[keys + ["delta_clr"]], on=keys, how="left", validate="one_to_one")
    assert len(b) == len(paired) == 10 and paired.delta_clr.notna().all()
    changes = paired.delta_clr.to_numpy()
    np.testing.assert_allclose(np.median(changes), 2.0583349161, atol=1e-6)
    rho, p, n = exact_spearman(delta, changes)
    row.update(n_pairs=len(paired), b_median_delta_clr=np.median(changes),
               b_n_increasing=(changes > 0).sum(), both_increasing=((changes > 0) & (delta > 0)).sum(),
               spearman_rho=rho, p_two_sided_exact=p, n_permutations=n)
    save(pd.DataFrame([row]), "cxcl13_summary")
    print(pd.Series(row).to_string())


def main():
    obj = ad.read_h5ad(ROOT / "data/processed/adata_tnk.h5ad")
    assert obj.n_obs == 39861 and obj.obs_names.is_unique and obj.var_names.is_unique
    labels = obj.obs[MAIN].astype(int)
    mapping = pd.read_csv(TABLES / "08_subcluster_annotations.csv").set_index("cluster")
    np.testing.assert_array_equal(labels.value_counts().sort_index(), mapping.sort_index().n_cells)
    assert labels.eq(10).sum() == 201 and obj.obs.loc[labels.eq(10), "Sample"].nunique() == 24
    genes = [g for g in PANEL if g in obj.var_names]
    print("原始 UMI 统计", obj.shape, "未收入矩阵的基因（不计为阴性）", sorted(set(PANEL) - set(genes)))
    matrix = obj.layers["counts"][:, obj.var_names.get_indexer(genes)].toarray()
    assert (matrix >= 0).all() and (matrix == np.floor(matrix)).all()
    counts = pd.DataFrame(matrix.astype(int), index=obj.obs_names, columns=genes)
    marker_summary(counts, obj.obs)
    pairs = pd.read_csv(TABLES / "07_patient_pairs.csv")
    delta = paired_summary(obj, pairs)
    cxcl13_summary(counts, obj.obs, pairs, delta)


if __name__ == "__main__":
    main()
