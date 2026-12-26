"""任务 16。仅从已发布的聚合表、说明和图复核结果，无需读取原始表达矩阵。"""
from pathlib import Path
import re

import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import false_discovery_control

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "results/tables"
FIG = ROOT / "results/figures"
NOTE = ROOT / "notes/16_macrophage_benchmark.md"
KEY = ["space", "resolution", "cluster"]


def table(name):
    file = TAB / ("16" + name + ".csv")
    df = pd.read_csv(file, encoding="utf-8-sig")
    forbidden = {"patient", "patient_id", "sample", "sample_id", "barcode", "cell_id", "donor_id", "obs_names"}
    assert not forbidden.intersection(df.columns.str.lower()), file
    assert not re.search(r"GSM[0-9]{5,}|[ACGT]{16}-[0-9]", file.read_text(encoding="utf-8")), file
    assert len(df) and not df.duplicated().any(), file
    print(file.name, df.shape)
    return df


def indexed(name, keys):
    # 用完整键检查唯一性，避免在汇总中重复计数。
    frame = table(name).set_index(keys)
    assert frame.index.is_unique, name
    return frame


def check_a():
    pca = table("a_pca")
    np.testing.assert_allclose(pca.variance_ratio.cumsum(), pca.cumulative, atol=1e-6)
    assert len(pca) == 50 and pca.variance_ratio.gt(0).all()
    comp = indexed("a_space_comparison", KEY[:2])
    sizes = indexed("a_cluster_sizes", KEY)
    assert len(comp) == 6 and len(sizes) == 82
    assert sizes.groupby(level=[0,1]).cells.sum().eq(18993).all()
    np.testing.assert_array_equal(sizes.groupby(level=[0,1]).size(), comp.clusters.sort_index())
    assert (sizes[["from_2", "from_4", "from_16"]].sum(axis=1) == sizes.cells).all()
    for col, n in zip(["from_2", "from_4", "from_16"], [10216, 7922, 855], strict=True):
        assert sizes.groupby(level=[0,1])[col].sum().eq(n).all()
    top, panel = table("a_markers_top20"), table("a_markers_panel")
    for t, k in ((top, 20), (panel, 25)):
        assert len(t) == k*len(sizes) and not t.duplicated(KEY+["gene"]).any()
        assert t.groupby(KEY).size().eq(k).all()
    assert top.groupby(KEY).wilcoxon_z.diff().dropna().le(0).all()
    np.testing.assert_allclose(panel.detected_pct, panel.detected_n*100/panel.cells)
    states = indexed("a_states", KEY)
    pd.testing.assert_series_equal(sizes.cells.sort_index(), states.cells.sort_index())
    effect = table("a_paired_clr")
    for _, g in effect.groupby(KEY[:2]):
        assert g.n_pairs.eq(10).all() and g.bh_family_size.eq(len(g)).all()
        assert (g.n_pairs_positive_clr + g.n_pairs_negative_clr).le(10).all()
        np.testing.assert_allclose(false_discovery_control(g.p_value.to_numpy()), g.q_bh, atol=1e-10)
    sub = indexed("a_subgroups", "cluster")
    e = effect.query("space=='harmony' and resolution==.8").set_index("cluster")
    assert sub.cells.sum() == 18993 and sub.q_bh.lt(.05).sum() == 8
    np.testing.assert_allclose(sub.q_bh, e.q_bh)
    np.testing.assert_array_equal(sub.q_bh.lt(.05), sub.half_count_q_bh.lt(.05))
    np.testing.assert_array_equal(np.sign(sub.median_delta_clr_tumor_minus_normal),
                                  np.sign(sub.half_count_median_delta_clr))
    align = table("a_alignment")
    assert align.groupby(KEY[:2]).intersection.sum().eq(18993).all()
    np.testing.assert_allclose(align.groupby(KEY[:2]+["display_cluster"]).display_pct.sum(), 100)
    np.testing.assert_allclose(align.groupby(KEY).other_pct.sum(), 100)
    sources = table("a_ligand_sources")
    assert len(sources) == len(sizes)*4*5
    group = sources.groupby(["pool", "space", "resolution", "ligand"])
    for k in ("pooled_share_pct", "mean_sample_share_pct"):
        np.testing.assert_allclose(group[k].sum(), 100)
    ns = {"all":18993, "tumor":6486, "normal":12507, "paired_tumor":5600, "paired_normal":11803}
    for pool, total in ns.items():
        assert group.cells.sum().loc[pool].eq(total).all()
    # 直接从贡献表重建两类肿瘤池的份额及首位来源，不依赖报告中的四舍五入值。
    mid = sources.query("space == 'harmony' and resolution == 0.8")
    for pool, first in (("tumor", 2), ("paired_tumor", 3)):
        shares = mid[mid.pool.eq(pool)].pivot(index="cluster", columns="ligand", values="pooled_share_pct")
        for gene in shares:
            np.testing.assert_allclose(shares[gene], sub.loc[shares.index, f"{pool}_{gene}_share_pct"])
        pair = shares.loc[[2, 3]].sum()
        if pool == "tumor":
            np.testing.assert_allclose(pair[["IL10", "VEGFA", "CXCL9"]], [84.44, 84.29, 74.77], atol=.005)
        assert shares.VEGFA.idxmax() == first
        print(pool, "H2+H3 份额（%）", pair.round(3).to_dict(), "VEGFA 首位 H", first)
    print("16A 全部分区组成、配体守恒和替零敏感性通过")


def check_bc():
    benchmark = indexed("b_benchmark", "setting")
    sensitivity = indexed("b_sensitivity", "setting")
    assert len(benchmark) == len(sensitivity) == 6
    pd.testing.assert_series_equal(benchmark.loc["baseline"], sensitivity.loc["baseline"], check_dtype=False)
    assert benchmark.n_cells.eq(96699).all() and sensitivity.n_cells.eq(96699).all()
    assert benchmark.theta.dropna().tolist() == [.5,1,2,4,8]
    base = benchmark.loc["baseline"]
    better = (benchmark.same_sample_pct.lt(base.same_sample_pct)
              & benchmark.same_type_pct.gt(base.same_type_pct)
              & benchmark.nk_same_type_pct.gt(base.nk_same_type_pct))
    assert benchmark.loc[better, "theta"].tolist() == [.5, 1.]
    print("16B 三项权重均优于定版的 θ", benchmark.loc[better, "theta"].tolist())
    assert sensitivity.theta.eq(2).all()
    params = sensitivity[["pcs", "resolution", "hvg"]]
    assert params.drop("baseline").ne(params.loc["baseline"]).sum(axis=1).eq(1).all()
    ref = pd.read_csv(TAB / "04b_batch_diagnostics_pc030.csv").set_index("group")
    for k, p in (("raw", "before_"), ("baseline", "after_")):
        cols = ["same_sample_pct", "same_type_pct", "nk_same_type_pct"]
        expected = [ref.at["all",p+cols[0]], ref.at["all",p+cols[1]], ref.at["NK cells",p+cols[1]]]
        np.testing.assert_allclose(benchmark.loc[k,cols],expected,atol=6e-7,rtol=0)
    mapping, eff = table("c_mapping"), table("c_effects")
    summary = indexed("c_summary", "setting")
    assert len(eff) == 96 and not eff.duplicated(["setting", "cell_type"]).any()
    assert summary.index.equals(sensitivity.index)
    pd.testing.assert_frame_equal(summary[params.columns], params)
    orig = pd.read_csv(TAB / "12_broad_effects.csv").set_index("cell_type")
    baseline = eff[eff.setting.eq("baseline")].set_index("cell_type").loc[orig.index]
    cols = ["paired_median_pp", "clr_effect", "A_clr_effect", "B_clr_effect", "q_bh"]
    np.testing.assert_allclose(baseline[cols], orig[cols], atol=1e-10, rtol=0)
    assert not mapping.duplicated(["setting", "cluster"]).any()
    for k, row in summary.iterrows():
        q = eff[eff.setting.eq(k)]
        m = mapping[mapping.setting.eq(k)]
        assert len(m) == row.n_clusters == sensitivity.at[k,"n_clusters"]
        assert m.n_cells.sum() == 96699 and m.n_valid.sum() == q.mapped_cells.sum() == 96595
        assert m.n_valid.eq(0).equals(m.mapped_type.isna()) and m.n_top.ge(m.n_second).all()
        totals = m.groupby("mapped_type").n_valid.sum().reindex(q.cell_type, fill_value=0)
        np.testing.assert_array_equal(totals, q.mapped_cells)
        np.testing.assert_array_equal(q.target, orig.loc[q.cell_type, "robust_primary"])
        np.testing.assert_allclose(q.baseline_16_clr, orig.loc[q.cell_type, "clr_effect"])
        assert (m.n_valid - m.n_top).sum() == row.n_changed
        assert m.best_c3_match.sum()==1 and m.overlap_c3.sum()==10043
        np.testing.assert_allclose(m.jaccard_c3, m.overlap_c3/(10043+m.n_cells-m.overlap_c3))
        np.testing.assert_allclose(m.jaccard_c3.max(),row.jaccard_c3)
        assert m.loc[m.best_c3_match,"cluster"].item() == row.c3_match
        best = m.loc[m.best_c3_match].iloc[0]
        assert best.n_cells == row.match_n and best.overlap_c3 == row.overlap_c3
        np.testing.assert_allclose(row.recall_c3_pct, best.overlap_c3 * 100 / 10043)
        low = min(row.author_nk_pct,row.author_t_pct,row.nkg7_gnly_cd3_pct,row.nkg7_gnly_no_cd3_pct)
        for cut in (5,10,15):
            assert row[f"mixed_{cut:02d}"] == (row.jaccard_c3 >= .5 and low >= cut)
        missing = q.mapped_cells.eq(0)
        flags = ["direction_match", "q_lt_05", "direction_match_common", "three_directions_match",
                 "match_and_q_lt_05"]
        assert q.loc[missing, cols + ["p_exact", "baseline_common_clr"] + flags].isna().all().all()
        unavailable = " / ".join(q.loc[missing, "cell_type"])
        assert unavailable == ("" if pd.isna(row.missing_types) else row.missing_types)
        usable = q.loc[~missing]
        assert len(usable) == row.family_size and q.target.sum() == 7
        np.testing.assert_allclose(false_discovery_control(usable.p_exact.to_numpy()), usable.q_bh, atol=1e-10)
        t = usable.loc[usable.target]
        d = t.clr_effect * t.baseline_16_clr > 0
        sig = t.q_bh < .05
        common = t.clr_effect * t.baseline_common_clr > 0
        three = d & (t.clr_effect*t.A_clr_effect>0) & (t.clr_effect*t.B_clr_effect>0)
        assert len(t) == row.n_evaluable
        for name, mask in zip(flags, [d, sig, common, three, three & sig], strict=True):
            assert mask.sum() == row["n_" + name]
            np.testing.assert_array_equal(mask, t[name])
        print(k, "可评 / 同向 / BH 显著 / 完整判据", len(t), d.sum(), sig.sum(), (three & sig).sum(),
              "不可单评", unavailable or "无", "混合", row.mixed_10)
    alt = summary.drop("baseline")
    assert alt[["mixed_05", "mixed_10", "mixed_15"]].all().all()
    assert alt["missing_types"].dropna().to_dict() == {"pc20": "Treg", "hvg2000": "Treg"}
    assert alt[["n_evaluable", "n_direction_match", "n_q_lt_05", "n_match_and_q_lt_05"]].sum().tolist() == [33, 33, 29, 29]
    target = eff.loc[eff.target & eff.setting.ne("baseline")]
    passed = target.loc[target.match_and_q_lt_05.eq(True)].groupby("cell_type").size()
    assert passed.to_dict() == {"Treg": 3, "炎症单核细胞": 2, "NK/细胞毒 T 混合簇": 4,
                                "巨噬细胞": 5, "AT1": 5, "B 谱系": 5, "肿瘤上皮（工作注释）": 5}
    print("各类满足完整判据的档数", passed.to_dict())
    print("16B/C 复核通过，五档合计", alt[["n_evaluable","n_direction_match","n_q_lt_05","n_match_and_q_lt_05","mixed_10"]].sum().to_dict())


def check_files():
    for name in ("16a_macrophage_states", "16b_harmony_tradeoff", "16c_sensitivity"):
        with Image.open(FIG / (name+".png")) as pic:
            assert pic.width == 2800 and pic.height >= 1750
            print(name, pic.size)
            pic.verify()
    doc = NOTE.read_text(encoding="utf-8")
    assert all(f"### 16{k} 结论" in doc for k in "ABC")
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    for link in ("notes/16_macrophage_benchmark.md", "results/figures/16c_sensitivity.png", "scripts/task16_validate.py"):
        assert f"]({link})" in readme and (ROOT / link).is_file()
    rels = re.findall(r"\]\((\.\./[^)]+)\)", doc)
    for rel in rels:
        assert (NOTE.parent / rel).is_file(), rel
    assert not re.search(r"GSM[0-9]{5,}|[ACGT]{16}-[0-9]", doc)
    print("本地链接", len(rels), "项全部可访问")


if __name__ == "__main__":
    check_a()
    check_bc()
    check_files()
