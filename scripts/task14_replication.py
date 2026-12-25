"""任务 14。只读作者注释和取材信息，写出按队列汇总的配对 CLR 结果。"""
from argparse import ArgumentParser
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, rankdata, wilcoxon

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
LOCAL = ROOT / "data/interim"
LEADER = "Leader_Merad_2021"
NORMAL, TUMOR = "normal_adjacent", "tumor_primary"
PARTS = ["Treg", "NK", "B_lineage", "Other"]
EXPECTED = np.array([1, -1, 1])
LUCA_FIELDS = ["study", "dataset", "disease", "tissue", "origin", "sample",
               "donor_id", "doublet_status", "ann_fine"]


def obs_only(path, keys):
    # 只解码 obs 指定列，不加载表达矩阵。
    with h5py.File(path) as h:
        return pd.DataFrame({k: ad.io.read_elem(h["obs"][k]) for k in keys})


def reference(path, mapping):
    # 从 GEO SOFT 提取真实患者号，不能通过样本名后缀猜配对。
    records = []
    with path.open(encoding="utf-8-sig") as lines:
        for line in lines:
            key, _, value = line.strip().partition(" = ")
            if key == "^SAMPLE":
                records.append({})
            elif key == "!Sample_title":
                records[-1]["sample"] = value
            elif key == "!Sample_characteristics_ch1":
                field, _, content = value.partition(": ")
                if field in ("patient id", "tissue origin abbrevation"):
                    records[-1][field] = content.strip()
    geo = pd.DataFrame(records).rename(columns={"patient id": "donor_id"})
    geo["origin"] = geo["tissue origin abbrevation"].map({"nLung": NORMAL, "tLung": TUMOR})
    geo = geo.dropna(subset=["origin"])
    assert geo.donor_id.notna().all() and not geo.duplicated(["donor_id", "origin"]).any()
    paired = geo[geo.groupby("donor_id").origin.transform("nunique") == 2]
    assert len(paired) == 20
    obs = obs_only(ROOT / "data/processed/adata_annotated.h5ad",
                   ["Sample", "Cell_type", "Cell_subtype", "include_in_major_stats", "leiden"])
    assert len(obs) == 96699 and obs.include_in_major_stats.eq(obs.leiden.astype(int) < 23).all()
    ref = obs[obs.include_in_major_stats].rename(
        columns={"Sample": "sample", "Cell_type": "broad", "Cell_subtype": "label"})
    ref = ref.merge(paired[["sample", "donor_id", "origin"]], on="sample", validate="m:1")
    ref["label"] = ref.label.astype("string").fillna("[missing]")
    rules = mapping[mapping.source == "GSE131907"]
    ref = ref.merge(rules, how="left", on=["broad", "label"], validate="m:1")
    assert len(ref) == 77858 and ref.component.notna().all()
    print("Kim 作者粗标 NK、细标 NK、交集", (ref.broad == "NK cells").sum(),
          (ref.label == "NK").sum(), ((ref.broad == "NK cells") & (ref.label == "NK")).sum())
    return ref


def external(path, sample_sheet, mapping):
    # 主队列与补充队列均从研究白名单选取，避免纳入图谱内的 Kim 等其他研究。
    atlas = (obs_only(path, LUCA_FIELDS) if path.suffix == ".h5ad" else
             pd.read_csv(path, usecols=LUCA_FIELDS, dtype="category", keep_default_na=False))
    assert len(atlas) == 1283972
    lung = atlas[(atlas.disease == "lung adenocarcinoma") & (atlas.tissue == "lung")
                 & atlas.origin.isin([NORMAL, TUMOR])]
    n = lung.groupby(["study", "donor_id"], observed=True).origin.nunique()
    print("LuCA 各研究 LUAD 配对数", n.eq(2).groupby(level=0, observed=True).sum().to_dict())
    paired = lung[lung.study.isin([LEADER, "UKIM-V"]) &
                  lung.groupby(["study", "donor_id"], observed=True).origin.transform("nunique").eq(2)].copy()
    assert paired.doublet_status.eq("singlet").all()
    for key in ["sample", "donor_id"]:
        assert set(paired[key]).isdisjoint(atlas.loc[atlas.study == "Kim_Lee_2020", key])
        assert not paired[key].isin(["", "nan", "unknown"]).any() and paired[key].notna().all()
    assert paired.groupby("sample", observed=True)[["study", "donor_id", "origin"]].nunique().eq(1).all().all()
    rules = mapping[mapping.source == "LuCA"].set_index("label")
    assert rules.index.is_unique
    paired["component"] = paired.ann_fine.astype(str).map(rules.component)
    assert paired.component.notna().all() and set(paired.ann_fine) == set(rules.index)
    lead, ukim = paired[paired.study == LEADER], paired[paired.study == "UKIM-V"]
    assert set(ukim.dataset) == {"UKIM-V", "UKIM-V-2"}
    assert lead.dataset.astype(str).str.startswith(LEADER + "_").all()
    assert set(ukim.donor_id).isdisjoint(lead.donor_id)
    assert len(lead) == 198390 and len(ukim) == 86386
    assert ukim["sample"].nunique() == 24

    # 双向比较患者集合，再逐个核对实际纳入的文库和两侧制备方式。
    geo = pd.read_csv(sample_sheet, dtype=str, keep_default_na=False)
    geo = geo[(geo.Species == "human") & (geo.disease == "LUAD")
              & geo.tissue.isin(["Normal", "Tumor"])].copy()
    geo["origin"] = geo.tissue.map({"Normal": NORMAL, "Tumor": TUMOR})
    geo["sample"] = LEADER + "_" + geo.sample_ID
    geo["donor_id"] = LEADER + "_" + geo.patient_ID
    eligible = geo[geo.groupby("donor_id").origin.transform("nunique") == 2]
    assert set(eligible.donor_id) == set(lead.donor_id)
    keys = ["sample", "donor_id", "origin"]
    check = lead[keys].drop_duplicates().merge(eligible[keys + ["prep"]], how="left",
                                               on=keys, validate="1:1")
    assert check.prep.notna().all() and check.origin.value_counts().sort_index().tolist() == [31, 31]
    profiles = check.groupby(["donor_id", "origin"]).prep.agg(lambda x: tuple(sorted(x))).unstack()
    assert profiles[NORMAL].equals(profiles[TUMOR])
    cd45 = check.prep.str.startswith("CD45+").groupby(check.donor_id).all()
    print("GEO 匹配文库数、同制备配对数、仅 CD45 配对数", len(check), len(profiles), cd45.sum())
    return lead, lead[lead.donor_id.isin(cd45[cd45].index)], ukim


def exact_p(diff):
    """符号翻转的精确双侧概率。动态规划累加秩和频数，允许并列和零差。"""
    x = diff[diff != 0]
    if not len(x):
        return 1.0
    ranks = (rankdata(abs(x), method="average") * 2).astype(int)
    counts = np.array([1], dtype=np.int64)
    for r in ranks:
        counts = np.pad(counts, (0, r)) + np.pad(counts, (r, 0))
    assert counts.sum() == 2 ** len(x)
    observed = abs(ranks @ np.sign(x))
    tail = abs(2 * np.arange(len(counts)) - ranks.sum()) >= observed
    p = counts[tail].sum() / counts.sum()
    if len(np.unique(ranks)) == len(ranks):
        np.testing.assert_allclose(p, wilcoxon(x, method="exact", alternative="two-sided").pvalue,
                                   rtol=0, atol=1e-14)
    return p


def summarize(name, cells, pairs, invalid=0, smooth=False):
    # 每个患者每侧先合并计数。后续工作均以患者为统计单位。
    counts = cells.groupby(["donor_id", "origin", "component"], observed=True).size()
    counts = counts.unstack(fill_value=0).reindex(columns=PARTS, fill_value=0)
    assert counts.shape == (2 * pairs, 4) and counts.to_numpy().sum() == len(cells)
    # 预设乘法替零要求剩余质量严格为正，不符合者整对移除。
    prop = counts.div(counts.sum(axis=1), axis=0)
    zero = prop.eq(0)
    delta = prop.mask(zero).min(axis=1) / 2
    scale = 1 - zero.sum(axis=1) * delta
    unusable = counts.index[scale <= 0].get_level_values("donor_id").unique()
    assert len(unusable) == invalid
    if smooth:
        # 单独保留全部筛查配对的敏感性分析，不参与主判定。
        adjusted = counts + 0.5
        filled = adjusted.div(adjusted.sum(axis=1), axis=0)
    else:
        keep = ~counts.index.get_level_values("donor_id").isin(unusable)
        filled = (prop.mul(scale, axis=0) + zero.mul(delta, axis=0))[keep]
        cells = cells[~cells.donor_id.isin(unusable)]
        counts = counts[keep]
        assert (counts > 0).all().all()
        pairs -= invalid
    assert len(cells) == counts.to_numpy().sum() and len(counts) == 2 * pairs
    np.testing.assert_allclose(filled.sum(axis=1), 1, rtol=0, atol=1e-12)
    assert filled.gt(0).all().all()
    logs = np.log(filled)
    clr = logs.sub(logs.mean(axis=1), axis=0)
    diff = clr.xs(TUMOR, level="origin") - clr.xs(NORMAL, level="origin")
    assert diff.shape == (pairs, 4) and np.isfinite(diff).all().all()
    np.testing.assert_allclose(diff.sum(axis=1), 0, rtol=0, atol=1e-12)
    d = diff.to_numpy()[:, :3]
    effects = np.median(d, axis=0)
    p = np.array([exact_p(x) for x in d.T])
    q = false_discovery_control(p, method="bh")
    agree = (d * EXPECTED > 0).sum(axis=0)
    print(name, "配对、文库、细胞、四项计数、零项", pairs, cells["sample"].nunique(),
          len(cells), counts.sum().tolist(), counts.eq(0).sum().tolist())
    return pd.DataFrame(dict(analysis=name, pairs=pairs, cells=len(cells), target=PARTS[:3],
                             median_delta_clr=effects, p_exact=p, q_bh=q,
                             n_concordant=agree, concordant_fraction=agree/pairs,
                             n_zero_diff=(d == 0).sum(axis=0), expected_sign=EXPECTED,
                             direction_match=effects * EXPECTED > 0))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--luca", type=Path, default=LOCAL / "14_local/luca_obs.csv.gz")
    parser.add_argument("--kim-geo", type=Path, default=LOCAL / "07_geo_family.txt")
    parser.add_argument("--leader-geo", type=Path, default=LOCAL / "task14/leader_samples.csv.gz")
    args = parser.parse_args()
    mapping = pd.read_csv(TABLES / "14_annotation_mapping.csv", keep_default_na=False)
    assert len(mapping) == 110 and set(mapping.component) == set(PARTS)
    ref = reference(args.kim_geo, mapping)
    lead, cd45, ukim = external(args.luca, args.leader_geo, mapping)
    result = pd.concat([summarize("GSE131907", ref, 10), summarize("GSE154826", lead, 24, invalid=1),
                        summarize("GSE154826_CD45", cd45, 23, invalid=1),
                        summarize("GSE154826_all_half", lead, 24, invalid=1, smooth=True),
                        summarize("UKIM-V", ukim, 12)],
                       ignore_index=True)
    assert len(result) == 15 and result.notna().all().all()
    print(result.to_string(index=False, float_format=lambda v: f"{v:.8g}"))
    primary = result[result.analysis == "GSE154826"]
    match, sig = primary.direction_match.sum(), (primary.q_bh < .05).sum()
    print("主判定：同向项数", match, "q < 0.05 项数", sig, "复现成功", match == 3 and sig >= 2)
    result.to_csv(TABLES / "14_replication.csv", index=False, float_format="%.15g")


if __name__ == "__main__":
    main()
