"""任务 17。默认独立核对公开汇总，加 --local 时从原表重算分数、检验与年度 KM。"""
from argparse import ArgumentParser
from math import erfc, sqrt
from pathlib import Path
import re

import numpy as np
import pandas as pd
from PIL import Image

from task17_preflight import GENES, INPUTS, LOCAL, MC3, NONSILENT, ROOT, SIG, TAB, digest

N = {"cohort": 1, "groups": 5, "marker_coverage": 40, "signature_summary": 12,
     "tissue": 9, "paired": 3, "associations": 20, "tmb_sensitivity": 5, "survival": 3, "km_years": 36}
SIZES = {"signature_boxes": 1732, "mutation_forest": 2642, "survival_km": 1890}
BLOCK = re.compile(r"TCGA-[0-9A-Z]{2}-[0-9A-Z]{4}|GSM[0-9]{5,}|[ACGT]{16}-[0-9]|gh[pousr]_[A-Za-z0-9]{20,}")


def close(x, y, tol=1e-11):
    np.testing.assert_allclose(x, y, rtol=1e-9, atol=tol)


def read_tables():
    result = {}
    for key, count in N.items():
        path = TAB / f"17_{key}.csv"
        assert not BLOCK.search(path.read_text(encoding="utf-8"))
        df = pd.read_csv(path)
        assert len(df) == count and not df.duplicated().any()
        assert not df.isna().any().any()
        assert not set(df.columns.str.lower()).intersection({"sample", "patient", "patient_id", "sample_id", "barcode"})
        result[key] = df
    print("公开汇总表", len(result), "行数", sum(N.values()))
    return result


def check_bh(df):
    # 自行按排序后的 p 值逆序累积最小值，覆盖很小的 q。
    n = len(df)
    assert df.family_size.eq(n).all() and df.p.between(0, 1).all()
    s = df.sort_values("p")
    q = np.minimum.accumulate((s.p.to_numpy()*n/np.arange(1, n+1))[::-1])[::-1]
    close(s.q_bh, q, 0)


def public(d):
    f = d["cohort"].iloc[0]
    assert f.expression_samples == f.tumor + f.normal + f.recurrence_excluded == 576
    assert f.main == f.tumor-f.tumor_no_mc3 == f.mc3-f.mc3_no_tumor_rna == 509
    assert f.pairs == f.normal-f.normal_only == f.main-f.tumor_only == 58
    assert f.os_valid == f.main-f.os_zero-f.os_missing == f.os_events+f.os_censored == 496
    assert f.main == f.main_patient_count == f.main_with_os
    cov = d["marker_coverage"]
    assert cov.present.all() and cov.used.all() and cov.sd.gt(0).all() and cov.detected.le(cov.n).all()
    assert not cov.duplicated(["marker", "population"]).any()
    close(cov.detect_pct, 100*cov.detected/cov.n)
    for s, markers in SIG.items():
        assert set(cov[cov.signature == s].marker) == set(markers)
    for pop, fam in d["tissue"].groupby("population"):
        check_bh(fam)
        assert fam.direction_match.all() and fam.q_bh.lt(.05).all()
        assert fam.n_first.eq(dict(main=509, tumor_all=515, tumor_disjoint=451)[pop]).all()
        assert fam.n_second.eq(59).all()
        for row in fam.itertuples():
            sub = d["signature_summary"].query("signature == @row.signature").set_index("population")
            close([row.median_first, row.median_second], sub.loc[[pop, "normal"], "median"])
            assert np.sign(row.delta) == np.sign(row.median_diff) == row.expected_sign
    for k in ("paired", "associations", "tmb_sensitivity", "survival"):
        check_bh(d[k])
    assert d["paired"].q_bh.lt(.05).all() and (d["paired"].expected_sign*d["paired"].median_diff > 0).all()
    for k in ("tissue", "associations", "tmb_sensitivity"):
        v = d[k]
        n = v.n_first*v.n_second
        assert (n == v.wins + v.losses + v.ties).all()
        close(v.u, v.wins + v.ties/2)
        close(v.delta, (v.wins-v.losses)/n)
        close(v.median_diff, v.median_first-v.median_second)
    a, b = d["associations"], d["tmb_sensitivity"]
    assert (a.ci_low < a.delta).all() and (a.delta < a.ci_high).all()
    assert not a.duplicated(["gene", "outcome"]).any()
    for row in d["groups"].itertuples():
        g = a[a.gene == row.gene]
        assert set(g.outcome) == set(SIG) | {"TMB"}
        assert g.n_first.eq(row.mutant).all() and g.n_second.eq(row.wildtype).all()
        assert row.mutant+row.wildtype == f.main
        if row.gene in ("STK11", "KEAP1", "KRAS"):
            s = g[g.outcome != "TMB"]
            assert s.alignment.eq("opposite" if row.gene == "KRAS" else "same").all()
            assert s.delta.lt(0).all() and s.median_diff.lt(0).all()
    hits = set(zip(a[a.q_bh < .05].gene, a[a.q_bh < .05].outcome))
    assert hits == {("TP53", "TMB"), ("KEAP1", "TMB"), ("KEAP1", "Treg"),
                    ("EGFR", "TMB"), ("EGFR", "Cytotoxic")}
    assert set(b[b.q_bh < .05].gene) == {k for k, v in hits if v == "TMB"}
    m = a[a.outcome.eq("TMB")].set_index("gene").loc[b.gene]
    close(b.median_second, m.median_second)
    assert (b.delta.to_numpy() <= m.delta.to_numpy()).all()
    os = d["survival"]
    assert set(os[os.q_bh < .05].signature) == {"Treg", "B_lineage"}
    assert os.n_high.eq(248).all() and os.n_low.eq(248).all() and os.ties.eq(0).all()
    assert (os.events_high+os.events_low == f.os_events).all()
    close(os.chi2, os.observed_minus_expected**2/os.variance)
    close(os.p, [erfc(sqrt(x/2)) for x in os.chi2], 0)
    for _, group in d["km_years"].groupby(["signature", "group"]):
        assert group.year.tolist() == list(range(6)) and group.at_risk.iloc[0] == 248
        assert group.survival.iloc[0] == 1 and group.survival.is_monotonic_decreasing
        assert group.at_risk.is_monotonic_decreasing
    print("BH、样本分母、U 与 δ、TMB 敏感性、OS 通过。主关联", len(hits), "/ 20，OS", os.q_bh.lt(.05).sum(), "/ 3")


def verify_mw(x, y, row):
    """不调用 SciPy。以合并秩、并列项修正和正态分布尾概率重建 U 检验。"""
    a, b = len(x), len(y)
    total = a+b
    all_v = pd.Series(np.concatenate([x, y]))
    ties = all_v.value_counts().to_numpy()
    u = all_v.rank().iloc[:a].sum() - a*(a+1)/2
    var = a*b/12*(total+1 - (ties**3-ties).sum()/(total*(total-1)))
    p = erfc(max(0, abs(u-a*b/2)-.5)/sqrt(2*var))
    close([a, b, np.median(x), np.median(y), u], [row.n_first, row.n_second, row.median_first, row.median_second, row.u])
    close(p, row.p, 0)


def verify_pair(diff, row):
    # 无并列、无零差。在整数域独立计算所有 2^58 种符号的秩和分布。
    assert len(set(abs(diff))) == len(diff) == 58 and np.all(diff != 0)
    w = sum(i for i, v in enumerate(diff[np.argsort(abs(diff))], 1) if v > 0)
    dist = [1]
    for rank in range(1, 59):
        dist = [a+b for a, b in zip(dist+[0]*rank, [0]*rank+dist)]
    assert sum(dist) == 2**58
    p = 2*sum(dist[:min(w, len(dist)-1-w)+1])/2**58
    close(p, row.p, 0)
    close(np.median(diff), row.median_diff)
    assert (diff*row.expected_sign > 0).sum() == row.concordant


def verify_os(d, t, k):
    v = t[t["OS.time"].gt(0)]
    row = d["survival"].set_index("signature").loc[k]
    annual = d["km_years"].query("signature == @k").set_index(["group", "year"])
    cutoff = v[k].median()
    close(cutoff, row.threshold)
    high = v[k].ge(cutoff)
    time = v["OS.time"].to_numpy()
    dead = v.OS.to_numpy() == 1
    oe = var = 0.
    for group in ("high", "low"):
        use = high.to_numpy() if group == "high" else ~high.to_numpy()
        assert use.sum() == row["n_"+group] and (dead & use).sum() == row["events_"+group]
        sf, lives, risk_at = 1., [], []
        steps = np.unique(time[dead])
        for day in steps:
            risk = time >= day
            deaths = dead & (time == day)
            n, a, e, o = risk.sum(), (risk & use).sum(), deaths.sum(), (deaths & use).sum()
            if a:
                sf *= 1-o/a
            if group == "high":
                oe += o-e*a/n
                if n > 1:
                    var += e*(a/n)*(1-a/n)*(n-e)/(n-1)
            lives.append(sf)
        for year in range(6):
            day = year*365.25
            risk_at.append(((time >= day) & use).sum())
            close(([1.]+lives)[np.searchsorted(steps, day, side="right")], annual.loc[(group, year), "survival"])
        close(risk_at, annual.loc[group].at_risk)
    close([oe, var], [row.observed_minus_expected, row.variance])


def local(d):
    # 独立从矩阵以分块方式取标记，未复用预检缓存和生产脚本中的打分方法。
    assert all(digest(path) == sha for path, sha in INPUTS.items())
    markers = sum(SIG.values(), [])
    chunks = pd.read_csv(LOCAL / "HiSeqV2.gz", sep="\t", index_col=0, chunksize=512)
    raw = pd.concat([chunk.loc[chunk.index.isin(markers)] for chunk in chunks]).T
    mut = pd.read_csv(MC3, sep="\t", usecols=["sample", "gene", "effect"])
    clinical = pd.read_csv(LOCAL / "LUAD_clinicalMatrix", sep="\t", usecols=["sampleID"]).sampleID
    os = pd.read_csv(LOCAL / "LUAD_survival.txt", sep="\t", index_col="sample")
    ix = sorted(set(raw.index) & set(mut["sample"]) & set(clinical))
    assert len(ix) == 509 and all(k.endswith("-01") for k in ix)
    populations = {"main": ix, "normal": raw.index[raw.index.str.endswith("-11")],
                   "tumor_all": raw.index[raw.index.str.endswith("-01")], "matrix": raw.index}
    for row in d["marker_coverage"].itertuples():
        x = raw.loc[populations[row.population], row.marker].values
        close([len(x), (x > 0).sum(), *np.quantile(x, [0, .25, .5, .75, 1]), x.mean(), x.std(ddof=1)],
              [row.n, row.detected, row.minimum, row.q25, row.median, row.q75, row.maximum, row.mean, row.sd])
    sc = pd.DataFrame(index=raw.index[~raw.index.str.endswith("-02")])
    for k, genes in SIG.items():
        mat = raw.loc[ix, genes].values
        sc[k] = ((raw.loc[sc.index, genes].values-mat.mean(0))/mat.std(0, ddof=1)).mean(1)
    cache = pd.read_csv(LOCAL / "signature_scores.csv", index_col=0)
    assert sc.index.is_unique and cache.index.is_unique and set(cache.index) == set(sc.index)
    close(sc, cache.loc[sc.index, list(SIG)])
    t, n = sc.loc[ix].join(os[["OS.time", "OS"]]), sc.loc[populations["normal"]]
    assert t["OS.time"].isna().sum() == 9 and t["OS.time"].eq(0).sum() == 4
    sub = mut[mut.effect.isin(NONSILENT)]
    assert len(sub) == d["cohort"].nonsilent_unique.iloc[0]
    counts = sub["sample"].value_counts().reindex(ix, fill_value=0)
    t["TMB"] = counts/38
    for gene in GENES:
        hits = sub.loc[sub.gene.eq(gene), "sample"].value_counts().reindex(ix, fill_value=0)
        group = hits > 0
        for row in d["associations"].query("gene == @gene").itertuples():
            verify_mw(t.loc[group, row.outcome], t.loc[~group, row.outcome], row)
        rest = (counts-hits)/38
        verify_mw(rest[group], rest[~group], d["tmb_sensitivity"].set_index("gene").loc[gene])
    norm = n.copy()
    norm.index = norm.index.str[:12]+"-01"
    paired = t.index.intersection(norm.index)
    populations["tumor_disjoint"] = t.index.difference(paired)
    for row in d["signature_summary"].itertuples():
        v = sc.loc[populations[row.population], row.signature]
        close([len(v), v.mean(), v.std(), *v.quantile([.25, .5, .75])],
              [row.n, row.mean, row.sd, row.q25, row.median, row.q75])
        keep = v.between(row.q25 - 1.5*(row.q75-row.q25), row.q75 + 1.5*(row.q75-row.q25))
        close([v[keep].min(), v[keep].max()], [row.whisker_low, row.whisker_high])
    for row in d["tissue"].itertuples():
        verify_mw(sc.loc[populations[row.population], row.signature], n[row.signature], row)
    for row in d["paired"].itertuples():
        diff = (t.loc[paired, row.signature]-norm.loc[paired, row.signature]).values
        verify_pair(diff, row)
        verify_os(d, t, row.signature)
    print("独立重算通过。574 份打分、34 项 U 检验、3 项精确配对检验、3 项 log-rank 和 36 个年度节点。")


def check_report(doc, d):
    """按报告保留的小数位核对四张结果表，包括指数、符号与显著性加粗。"""
    trans = str.maketrans("−⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "--0123456789")
    rows = [[s.strip() for s in line.strip("|").split("|")] for line in doc.splitlines() if line.startswith("| ")]
    names = {"Treg": "Treg", "Cytotoxic": "细胞毒淋巴", "B_lineage": "B 谱系"}

    def compare(items, expected):
        tokens = re.findall(r"[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?", " ".join(items).translate(trans).replace(" × 10", "e"))
        assert len(tokens) == len(expected), (tokens, expected)
        for s, v in zip(tokens, expected, strict=True):
            base, _, exp = s.partition("e")
            unit = 10.**(int(exp or 0)-len(base.partition(".")[2]))
            assert abs(float(s)-v) <= .50000001*unit, (s, v)

    cov = d["marker_coverage"].set_index(["marker", "population"])
    tissues = d["tissue"].query("population == 'main'").set_index("signature")
    pairs = d["paired"].set_index("signature")
    os = d["survival"].set_index("signature")
    km = d["km_years"].set_index(["signature", "group", "year"])
    for k, markers in SIG.items():
        for marker in markers:
            line, = [r for r in rows if r[:2] == [names[k], marker]]
            a, b = (cov.loc[(marker, pop)] for pop in ("main", "normal"))
            compare(line[2:], [a.detected, b.detected, a["median"], a.q25, a.q75, b["median"], b.q25, b.q75])
        line, = [r for r in rows if r[0] == names[k] and len(r) == 8]
        t, p = tissues.loc[k], pairs.loc[k]
        compare(line[1:], [t.median_first, t.median_second, t.delta, t.q_bh, p.median_diff, p.concordant, p.pairs, p.q_bh])
        line, = [r for r in rows if r[0] == names[k] and len(r) == 7]
        s = os.loc[k]
        rates = [100*km.loc[(k, g, yr), "survival"] for yr in (3, 5) for g in ("high", "low")]
        compare(line[1:], [s.threshold, s.events_high, s.events_low, *rates, s.p, s.q_bh])
    for gene in GENES:
        line, = [r for r in rows if r[0] == gene]
        g = d["associations"].query("gene == @gene").set_index("outcome")
        compare([line[1]], [g.n_first.iloc[0], g.n_second.iloc[0]])
        for k, cell in zip([*SIG, "TMB"], line[2:], strict=True):
            compare([cell], [g.at[k, "delta"], g.at[k, "q_bh"]])
            assert cell.startswith("**") == (g.at[k, "q_bh"] < .05)
    print("报告数字核对通过。标记 10 行、组织 3 行、关联 20 项、总生存 3 行。")


def files(d):
    for stem, h in SIZES.items():
        path = ROOT / f"results/figures/17_{stem}.png"
        with Image.open(path) as im:
            assert im.size == (2800, h) and set(im.info) <= {"Software", "dpi"}
            im.verify()
        with Image.open(path) as im:
            # 验证成品四周留白及图内信号，避免输出空画布或裁切。
            rgb = np.asarray(im.convert("RGB"))
            ink = rgb.min(axis=2) < 200
            assert ink.mean() > .02
            assert not (ink[:16].any() or ink[-16:].any() or ink[:, :30].any() or ink[:, -30:].any())
            print(stem, im.size, "有效像素比例", round(ink.mean(), 4))
    note = ROOT / "notes/17_tcga_bridge.md"
    doc = note.read_text(encoding="utf-8")
    check_report(doc, d)
    links = set(re.findall(r"\]\((\.\./[^)]+)\)", doc))
    for link in links:
        assert (note.parent/link).is_file(), link
    assert all(f"../results/tables/17_{s}.csv" in links for s in N)
    assert all(f"../results/figures/17_{s}.png" in links for s in SIZES)
    for path in [note, *Path(__file__).parent.glob("task17_*.py")]:
        content = path.read_text(encoding="utf-8")
        assert not BLOCK.search(content)
        if path.suffix == ".py":
            compile(content, path.name, "exec")
    print("图、报告、相对链接及脚本语法核对完成，链接", len(links))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--local", action="store_true", help="加做本地原表核算，需要原始输入和逐样本分数")
    args = parser.parse_args()
    data = read_tables()
    public(data)
    if args.local:
        local(data)
    files(data)
