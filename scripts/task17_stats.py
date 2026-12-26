"""任务 17。先读预检，逐样本分数留本地，各检验家族分别校正并输出汇总。"""
import json

import numpy as np
import pandas as pd
import scipy
from scipy import stats

from task17_preflight import CACHE, GENES, LOCAL, MB, OUTCOMES, SIG, TAB, digest, save

SEED, REPS = 1701, 5000
DIRECTION = {"Treg": 1, "Cytotoxic": -1, "B_lineage": 1}
PRED = {"STK11": -1, "KEAP1": -1, "KRAS": 1}


def read_checked():
    manifest = json.loads((LOCAL / "preflight.json").read_text())
    for p in [CACHE, *(TAB / f"17_{k}.csv" for k in ("cohort", "groups", "marker_coverage"))]:
        assert digest(p) == manifest[p.name], "输入变化，请先复核预检"
    df = pd.read_csv(CACHE, sep="\t", index_col=0)
    assert df.index.is_unique and df.shape[0] == 574
    assert df.loc[df.population.ne("main"), GENES+["OS", "nonsilent"]].isna().all().all()
    coverage = pd.read_csv(TAB / "17_marker_coverage.csv")
    ref = coverage[coverage.population.eq("main")].set_index("marker")
    return df, ref


def scores():
    data, ref = read_checked()
    main = data.population.eq("main")
    score = pd.DataFrame(index=data.index)
    for k, markers in SIG.items():
        ok = [g for g in markers if ref.at[g, "used"]]
        assert ok
        raw = data[ok]
        mean, sd = raw[main].mean(), raw[main].std(ddof=1)
        np.testing.assert_allclose(mean, ref.loc[ok, "mean"])
        np.testing.assert_allclose(sd, ref.loc[ok, "sd"])
        z = (raw-mean)/sd
        np.testing.assert_allclose(z[main].mean(), 0, atol=1e-12)
        np.testing.assert_allclose(z[main].std(ddof=1), 1, atol=1e-12)
        score[k] = z.mean(axis=1, skipna=False)
    assert np.isfinite(score.values).all()
    score.insert(0, "population", data.population)
    score.to_csv(LOCAL / "signature_scores.csv", float_format="%.17g")
    print("本地签名分数", score.shape, "主集各均值", score.loc[main, list(SIG)].mean().round(10).to_dict())
    full = data.join(score[list(SIG)])
    full["TMB"] = full.nonsilent / MB
    t = full.loc[main].copy()
    n = full.loc[data.population.eq("normal")].copy()
    all_t = full.loc[data.population.ne("normal")].copy()
    assert [len(t), len(n), len(all_t)] == [509, 59, 515]
    for part in (t, n, all_t):
        part.index = part.index.str[:12]
        assert part.index.is_unique
    return t, n, all_t


def describe(v):
    q1, med, q3 = np.quantile(v, [.25, .5, .75])
    width = 1.5*(q3-q1)
    return dict(n=len(v), mean=v.mean(), sd=v.std(ddof=1), median=med, q25=q1, q75=q3,
                whisker_low=v[v >= q1-width].min(), whisker_high=v[v <= q3+width].max())


def bh(rows, size, name):
    frame = pd.DataFrame(rows)
    assert len(frame) == size and frame.p.between(0, 1).all()
    frame["q_bh"] = stats.false_discovery_control(frame.p.values, method="bh")
    frame["family_size"] = size
    print(name, "BH q < 0.05", (frame.q_bh < .05).sum(), "/", size)
    return frame


def mw(x, y):
    """第一组较高时 δ 为正。用所有两两比较直接验证 U 和并列处理。"""
    x, y = np.asarray(x), np.asarray(y)
    u, p = stats.mannwhitneyu(x, y, alternative="two-sided", method="asymptotic", use_continuity=True)
    diff = x[:, None] - y
    win, loss, tie = [(np.sign(diff) == k).sum() for k in (1, -1, 0)]
    assert win + loss + tie == diff.size and u == win + tie/2
    delta = (win-loss)/diff.size
    np.testing.assert_allclose(delta, 2*u/diff.size-1, atol=1e-14)
    mx, my = np.median(x), np.median(y)
    return dict(n_first=len(x), n_second=len(y), median_first=mx, median_second=my, median_diff=mx-my,
                wins=win, losses=loss, ties=tie, delta=delta, u=u, p=p)


def interval(x, y, rng):
    """独立突变组内按患者重抽。按两组排序位置求 δ，避免构造三维比较矩阵。"""
    x, y = np.asarray(x), np.sort(y)
    left, right = np.searchsorted(y, x, "left"), np.searchsorted(y, x, "right")
    out = np.empty(REPS)
    for i in range(0, REPS, 250):
        b = min(250, REPS-i)
        xx = rng.integers(0, len(x), size=(b, len(x)))
        yy = rng.integers(0, len(y), size=(b, len(y)))
        offsets = np.arange(b)[:, None]*len(y)
        counts = np.bincount((yy+offsets).ravel(), minlength=b*len(y)).reshape(b, len(y))
        cdf = np.pad(counts.cumsum(axis=1), ((0, 0), (1, 0)))
        rows = np.arange(b)[:, None]
        # 对每个 x 分别统计 y 小于、以及小于等于 x 的个数。
        total = (cdf[rows, left[xx]] + cdf[rows, right[xx]]).sum(axis=1)
        out[i:i+b] = total/(len(x)*len(y))-1
        if i == 0:
            brute = [np.sign(x[a, None]-y[bidx]).mean() for a, bidx in zip(xx[:3], yy[:3])]
            np.testing.assert_allclose(out[:3], brute, atol=1e-14)
    return np.quantile(out, [.025, .975])


def tissues(t, n, all_t):
    paired = t.index.intersection(n.index)
    apart = t.loc[~t.index.isin(n.index)]
    assert len(paired) == 58 and len(apart) == 451
    summary, tests, pairs = [], [], []
    for label, v in [("normal", n), ("main", t), ("tumor_all", all_t), ("tumor_disjoint", apart)]:
        for k in SIG:
            summary.append(dict(population=label, signature=k, **describe(v[k].to_numpy())))
        if label == "normal":
            continue
        rows = []
        for k, direction in DIRECTION.items():
            result = mw(v[k], n[k])
            rows.append(dict(population=label, signature=k, expected_sign=direction,
                             direction_match=direction*result["delta"] > 0, **result))
        tests.append(bh(rows, 3, label))
    for k, direction in DIRECTION.items():
        diff = (t.loc[paired, k]-n.loc[paired, k]).to_numpy()
        assert (diff != 0).all() and len(np.unique(abs(diff))) == len(diff)
        # 无并列、零差。整数频数直接累加双侧尾部，避免以 1 减接近 1 的概率。
        assert len(diff) < 63
        ranks = stats.rankdata(abs(diff)).astype(int)
        dist = np.array([1], dtype=np.int64)
        for r in ranks:
            dist = np.pad(dist, (0, r)) + np.pad(dist, (r, 0))
        assert dist.sum() == 2**len(diff)
        extreme = abs(2*np.arange(len(dist))-ranks.sum()) >= abs(ranks @ np.sign(diff))
        p = int(dist[extreme].sum()) / 2**len(diff)
        check = stats.wilcoxon(diff, method="exact", alternative="two-sided").pvalue
        np.testing.assert_allclose(p, check, atol=1e-14, rtol=0)
        pairs.append(dict(signature=k, pairs=len(diff), median_diff=np.median(diff), expected_sign=direction,
                          concordant=(direction*diff > 0).sum(), p=p))
    table = pd.concat(tests, ignore_index=True)
    save(pd.DataFrame(summary), "signature_summary")
    save(table, "tissue")
    paired_table = bh(pairs, 3, "paired")
    save(paired_table, "paired")
    print(table[["population", "signature", "median_first", "median_second", "delta", "p", "q_bh"]].to_string(index=False))
    print(paired_table.to_string(index=False))


def association(t):
    rows, sensitivity = [], []
    rng = np.random.default_rng(SEED)
    for gene in GENES:
        has = t[gene] > 0
        assert has.any() and not has.all()
        for k in OUTCOMES:
            x, y = t.loc[has, k], t.loc[~has, k]
            result = mw(x, y)
            low, high = interval(x, y, rng)
            pred = PRED.get(gene, 0) if k != "TMB" else 0
            actual = np.sign(result["delta"])
            alignment = "unassigned" if not pred else ("same" if actual == pred else ("opposite" if actual else "zero"))
            rows.append(dict(gene=gene, outcome=k, expected_sign=pred, alignment=alignment,
                             ci_low=low, ci_high=high, **result))
        # 只扣除该基因自己的变异，保持人群与分组不变。
        corrected = (t.nonsilent-t[gene])/MB
        assert corrected.ge(0).all() and corrected[~has].equals(t.loc[~has, "TMB"])
        sensitivity.append(dict(gene=gene, **mw(corrected[has], corrected[~has])))
    assoc = bh(rows, 20, "mutation")
    other = bh(sensitivity, 5, "TMB leave-gene-out")
    save(assoc, "associations")
    save(other, "tmb_sensitivity")
    print(assoc[["gene", "outcome", "median_first", "median_second", "delta", "ci_low", "ci_high", "p", "q_bh", "alignment"]].to_string(index=False))
    print(other[["gene", "delta", "p", "q_bh"]].to_string(index=False))


def kaplan(time, event):
    """同日死亡和删失以日初在险数计算，先处理死亡。"""
    days, counts = np.unique(time, return_counts=True)
    risk = len(time)-np.r_[0, counts.cumsum()[:-1]]
    deaths = np.bincount(np.searchsorted(days, time[event]), minlength=len(days))
    survival = np.cumprod(1-deaths/risk)
    curve = pd.DataFrame(dict(day=days, risk=risk, deaths=deaths, survival=survival))
    # 用 SciPy 的删失经验分布交叉核对所有台阶。
    data = stats.CensoredData.right_censored(time, ~event)
    np.testing.assert_allclose(stats.ecdf(data).sf.evaluate(days), survival, atol=1e-12)
    return curve, data


def logrank(time, event, high):
    """逐个死亡日计算高组观察数减期望数和超几何方差，允许同日多个事件。"""
    oe, var = 0., 0.
    for d in np.unique(time[event]):
        at = time >= d
        died = (time == d) & event
        a, b, k = (at & high).sum(), (at & ~high).sum(), died.sum()
        n = a+b
        oe += (died & high).sum()-k*a/n
        if n > 1:
            var += (a*b*k*(n-k))/(n*n*(n-1))
    assert var > 0
    z = oe/np.sqrt(var)
    return oe, var, z, stats.chi2.sf(z*z, df=1)


def survival(t):
    v = t[t["OS.time"].gt(0) & t.OS.isin([0, 1])]
    time, event = v["OS.time"].to_numpy(), v.OS.eq(1).to_numpy()
    assert (len(v), event.sum()) == (496, 179)
    tests, annual = [], []
    for k in SIG:
        cut = v[k].median()
        high = v[k].ge(cut).to_numpy()
        groups = []
        row = dict(signature=k, threshold=cut, ties=(v[k] == cut).sum())
        for name, flag in [("high", high), ("low", ~high)]:
            times, events = time[flag], event[flag]
            row[f"n_{name}"] = len(times)
            row[f"events_{name}"] = events.sum()
            curve, data = kaplan(times, events)
            groups.append(data)
            # 含单个事件日的曲线节点只供本地绘图。公开表仅存固定整年节点。
            curve.to_csv(LOCAL / f"km_{k}_{name}.csv", index=False)
            for year in range(6):
                day = year*365.25
                pos = curve.day.searchsorted(day, side="right")-1
                sf = curve.survival.iloc[pos] if pos >= 0 else 1.
                annual.append(dict(signature=k, group=name, year=year, at_risk=int((times >= day).sum()),
                                   survival=sf))
        oe, var, z, p = logrank(time, event, high)
        scipy_test = stats.logrank(*groups, alternative="two-sided")
        np.testing.assert_allclose([z, p], [scipy_test.statistic, scipy_test.pvalue], atol=1e-12)
        tests.append(dict(**row, observed_minus_expected=oe, variance=var, chi2=z*z, p=p))
    os = bh(tests, 3, "OS")
    save(os, "survival")
    save(pd.DataFrame(annual), "km_years")
    print(os.to_string(index=False))


if __name__ == "__main__":
    print("NumPy", np.__version__, "pandas", pd.__version__, "SciPy", scipy.__version__)
    main, normal, all_tumors = scores()
    tissues(main, normal, all_tumors)
    association(main)
    survival(main)
