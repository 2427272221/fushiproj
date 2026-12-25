"""任务 15。以残基为统计单位，参考替换不进入任何均值或检验。"""
import itertools

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, mannwhitneyu

from task15_sites import TABLE, SITES, PRIMARY, GENES

PAIRS = [("hotspot", "passenger"), ("hotspot", "nonhotspot"), ("nonhotspot", "passenger")]


def read_sites():
    raw = pd.read_csv(TABLE / "15_esm_scores.csv")
    plan = pd.read_csv(SITES)
    pd.testing.assert_frame_equal(raw[plan.columns], plan)
    assert (raw.window_start <= raw.pos).all() and (raw.pos <= raw.window_end).all()
    assert (raw.window_end - raw.window_start + 1 == np.where(raw.gene.eq("KRAS"), 188, 393)).all()
    assert raw.ln_p_wt.le(0).all() and raw.ln_p_mut.le(0).all()
    np.testing.assert_allclose(raw.llr, raw.ln_p_mut - raw.ln_p_wt, atol=1e-8)
    assert raw.site_llr.isna().equals(raw.group.eq("reference"))
    observed = raw[raw.n_variant_donors > 0].copy()
    assert len(observed) == 261
    keys = ["group", "gene", "pos"]
    np.testing.assert_allclose(observed.groupby(keys).llr.transform("mean"),
                               observed.site_llr, atol=1e-8)
    # 同一位置的替换在本表合并成一行，直接给出主检验使用的数值。
    sites = observed.groupby(keys, as_index=False).agg(
        wt=("wt", "first"), protein=("protein", "first"),
        substitutions=("variant", "|".join), variants=("llr", "size"),
        site_llr=("llr", "mean"),
    )
    assert len(sites) == 194 and not sites.duplicated(["gene", "pos"]).any()
    print("指定替换（单独参考行不计入统计）")
    print(raw[raw.variant.isin(["G12C", "G12D", "G12V", "L858R", "R175H", "R248Q",
                                "R248L", "R248P", "R248W", "R273H"])]
          [["gene", "variant", "n_variant_donors", "llr", "site_llr"]].to_string(index=False))
    return sites


def summary(frame, keys):
    x = frame.groupby(keys, sort=True).agg(
        n_sites=("pos", "size"), n_variants=("variants", "sum"),
        min_llr=("site_llr", "min"), q25=("site_llr", lambda z: z.quantile(.25)),
        median_llr=("site_llr", "median"), q75=("site_llr", lambda z: z.quantile(.75)),
        max_llr=("site_llr", "max"), mean_llr=("site_llr", "mean"),
    ).reset_index()
    x["mean_damage"] = -x.mean_llr
    return x


def tests(sites):
    rows = []
    for a, b in PAIRS:
        va, vb = [sites.loc[sites.group == g, "site_llr"].to_numpy() for g in (a, b)]
        assert min(len(va), len(vb)) >= 30
        u, p = mannwhitneyu(va, vb, alternative="two-sided", method="asymptotic",
                            use_continuity=True)
        # 同时用逐对符号和 U 复核 δ 的方向与分母。
        delta = np.sign(va[:, None] - vb[None, :]).mean()
        assert abs(delta - (2*u/(len(va)*len(vb)) - 1)) < 1e-12
        rows.append(dict(group_a=a, group_b=b, n_a=len(va), n_b=len(vb),
                         median_a=np.median(va), median_b=np.median(vb),
                         median_diff=np.median(va)-np.median(vb), cliffs_delta=delta,
                         u_a=u, p=p))
    out = pd.DataFrame(rows)
    out["q"] = false_discovery_control(out.p, method="bh")
    assert out.q.between(0, 1).all()
    return out


def main():
    sites = read_sites()
    by_gene = summary(sites, ["gene"])
    assert set(by_gene.gene) == set(GENES)
    group_gene = summary(sites, ["gene", "group"])
    assert set(itertools.product(PRIMARY, ["hotspot", "nonhotspot"])).issubset(
        set(zip(group_gene.gene, group_gene.group)))
    groups = summary(sites, ["group"])
    comparisons = tests(sites)
    for name, frame in [("residues", sites), ("groups", groups), ("tests", comparisons),
                        ("genes", by_gene), ("gene_groups", group_gene)]:
        frame.to_csv(TABLE / f"15_esm_{name}.csv", index=False, float_format="%.12g")
        if name == "residues":
            print("实测残基行数", len(frame), "入选替换合计", frame.variants.sum())
        else:
            print(name, frame.to_string(index=False), sep="\n")
    primary = comparisons.iloc[0]
    print("主比较达到预期", bool(primary.median_diff < 0 and primary.cliffs_delta < 0
                              and primary.q < .05))


if __name__ == "__main__":
    main()
