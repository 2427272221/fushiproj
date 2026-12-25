"""任务 13B 补充对照。不改分群、主检验或已有结果，只输出跨样本汇总。"""
import argparse

import numpy as np
import pandas as pd

from task13_plot import ROOT, TAB, Canvas, INK, JADE, RED, LABEL, VIOLET

KEY = "leiden_tnk_uncorrected_r0p8"
SIGNAL = ["SPINK2", "KRT81", "KRT86"]
EPI = ["EPCAM", "KRT8", "KRT18", "KRT19"]
MATCH = TAB / "13_ilc_matched.csv"
ROBUST = TAB / "13_ilc_sensitivity.csv"


def matched_controls(obj):
    """同一份样本内取总 UMI 最接近的 20 个其他 T/NK，每个目标细胞权重相等。"""
    focus = obj.obs[KEY].astype(int).eq(10).to_numpy()
    samples = obj.obs.Sample.astype(str).to_numpy()
    depth = obj.obs.total_counts.to_numpy(dtype=float)
    assert focus.sum() == 201 and (~focus).sum() == 39660 and depth.min() > 0
    panel = SIGNAL + EPI
    idx = obj.var_names.get_indexer(panel)
    assert (idx >= 0).all()
    pos = pd.DataFrame(obj.layers["counts"][:, idx].toarray() > 0, columns=panel)
    pos["signal_any"] = pos[SIGNAL].any(axis=1)
    pos["epi_any"] = pos[EPI].any(axis=1)
    pos["both"] = pos.signal_any & pos.epi_any
    ix = np.flatnonzero(focus)
    matched = []
    for i in ix:
        pool = np.flatnonzero((samples == samples[i]) & ~focus)
        assert len(pool) >= 20
        # 距离相同按原始行序取，单个目标不重复选取，不同目标可共享参照。
        closest = np.argsort(np.abs(np.log(depth[pool]/depth[i])), kind="stable")[:20]
        matched.append(pool[closest])
    matched = np.array(matched)
    assert not focus[matched].any() and (samples[ix, None] == samples[matched]).all()
    gaps = np.abs(depth[matched] / depth[ix, None] - 1)
    target = pos.values[ix].astype(float)
    expected = pos.values[matched].mean(axis=1)
    diffs = pd.DataFrame(target - expected, columns=pos.columns).groupby(samples[ix]).mean()
    assert len(diffs) == 24
    out = pd.DataFrame(dict(
        marker=pos.columns, n_target=len(ix), n_samples=len(diffs), controls_per_cell=matched.shape[1],
        n_unique_controls=len(np.unique(matched)), median_abs_depth_gap_pct=np.median(gaps)*100,
        p95_abs_depth_gap_pct=np.quantile(gaps, .95)*100,
        target_pct=target.mean(axis=0)*100, other_pct=pos.loc[~focus].mean().values*100,
        matched_pct=expected.mean(axis=0)*100, difference_pp=(target-expected).mean(axis=0)*100,
        samples_higher=diffs.gt(1e-10).sum().values))
    out.to_csv(MATCH, index=False, float_format="%.10g")


def rare_sensitivity(obs):
    """固定任务 8 的分母，考察零替换和逐对留一对中位差的影响，不追加检验。"""
    pairs = pd.read_csv(TAB / "07_patient_pairs.csv")
    use = obs.loc[obs.tnk_composition_included.astype(bool)]
    counts = pd.crosstab(use.Sample.astype(str), use[KEY].astype(int))
    assert counts.shape == (26, 12) and len(use) == 39854 and counts[10].sum() == 201
    assert len(pairs) == pairs.patient.nunique() == 10
    counts = counts.loc[list(pairs.normal) + list(pairs.tumor)]
    assert counts.index.is_unique and counts.to_numpy().sum() == 33592
    assert (counts[10].iloc[:10].sum(), counts[10].iloc[10:].sum()) == (46, 134)
    raw = counts.div(counts.sum(axis=1), axis=0)
    zero = raw.eq(0)
    rows = []
    for fraction in (.25, .5, 1.):
        delta = raw.mask(zero).min(axis=1)*fraction
        scale = 1 - zero.sum(axis=1)*delta
        assert (scale > 0).all()
        x = raw.mul(scale, axis=0).add(zero.mul(delta, axis=0))
        np.testing.assert_allclose(x.sum(axis=1), 1)
        clr = np.log(x).sub(np.log(x).mean(axis=1), axis=0)
        d = clr[10].to_numpy()[10:] - clr[10].to_numpy()[:10]
        loo = [np.median(np.delete(d, k)) for k in range(10)]
        rows.append(dict(min_positive_fraction=fraction, n_pairs=10, n_positive=int((d>0).sum()),
                         median_delta_clr=np.median(d), loo_min=min(loo), loo_max=max(loo)))
    pd.DataFrame(rows).to_csv(ROBUST,index=False,float_format="%.10g")


def verify():
    m = pd.read_csv(TAB / "13_ilc_markers.csv")
    j = pd.read_csv(TAB / "13_ilc_joint.csv")
    for frame, name in [(m,"gene"), (j,"event")]:
        assert not frame.duplicated(["group", name]).any()
        assert frame.group.nunique() == 14
        np.testing.assert_allclose(frame.n_detected / frame.n_cells * 100, frame.pct_detected)
        wide = frame.pivot(index=name, columns="group", values="n_detected")
        np.testing.assert_array_equal(wide.drop(columns=["10","other"]).sum(axis=1), wide.other)
    assert (m.n_single_umi <= m.n_detected).all() and (m.n_detected <= m.n_umi).all()
    a = pd.read_csv(MATCH).set_index("marker")
    s = pd.read_csv(ROBUST).set_index("min_positive_fraction")
    for group, column in [("10","target_pct"), ("other","other_pct")]:
        genes = m[m.group == group].set_index("gene")
        events = j[j.group == group].set_index("event")
        np.testing.assert_allclose(a.loc[SIGNAL+EPI, column], genes.loc[SIGNAL+EPI,"pct_detected"])
        keys = ["_or_".join(SIGNAL), "_or_".join(EPI), "signal_and_epi"]
        np.testing.assert_allclose(a.loc[["signal_any","epi_any","both"], column], events.loc[keys,"pct_detected"])
    np.testing.assert_allclose(a.target_pct-a.matched_pct, a.difference_pp, atol=1e-8)
    p = pd.read_csv(TAB / "13_ilc_paired.csv").set_index("resolution_key").loc[KEY]
    ref = pd.read_csv(TAB / "08_paired_clr_excluding_7.csv")
    ref = ref[(ref.resolution_key == KEY) & (ref.cluster == 10)].iloc[0]
    for k in ["median_delta_clr_tumor_minus_normal","n_pairs_positive_clr","p_value","q_bh","bh_family_size"]:
        np.testing.assert_allclose(p[k], ref[k])
    np.testing.assert_allclose(s.loc[.5,"median_delta_clr"], p.median_delta_clr_tumor_minus_normal)
    assert s.loc[.5,"n_positive"] == p.n_pairs_positive_clr == 9
    assert (s.loo_min <= s.median_delta_clr).all() and (s.loo_max >= s.median_delta_clr).all()
    print("配对汇总、逐簇与匹配对照核对通过", len(m), len(j), "行")
    print(a.to_string(float_format=lambda x:f"{x:.4f}"))
    print(s.to_string())
    print("主分析 ΔCLR、双侧 P、BH q", p.median_delta_clr_tumor_minus_normal, p.p_value, p.q_bh)
    return m, j, a, p


def plot(m, j, a, p):
    c = Canvas()
    c.title("13B   /   稀有群", "亚簇 10 呈 ILC 样特征，细胞身份仍有异质性",
            "未校正 T/NK 分区    /    Leiden 0.8    /    201 个细胞，覆盖 24 份样本    /    原始 UMI > 0 记为检出")
    c.line(810,160,810,712)
    c.text(56,174,"谱系线索",25,INK,True)
    c.text(855,174,"可疑转录本与上皮参照",25,INK,True)
    for left, x, dx, ref in [(56,285,309,"其余 T/NK"),(855,1060,260,"同样本深度匹配")]:
        c.text(left,220,"标记或组合",18,LABEL)
        c.text(x+dx/2,220,"检出率   0 — 100%",18,LABEL,False,"center")
        c.text(x+dx+80,220,"簇 10",18,JADE,True,"right")
        c.text(x+dx+191,220,ref,15,LABEL,False,"right")
    def row(y, key, val, ref, right=False):
        left, x, dx = (855,1060,260) if right else (56,285,309)
        c.text(left,y,key,19,INK,True)
        c.line(x,y,x+dx,y)
        c.line(x+ref*dx/100,y,x+val*dx/100,y,LABEL,2)
        c.dot(x+ref*dx/100,y,6,"white",edgecolor=LABEL,lw=1.2,zorder=3)
        c.dot(x+val*dx/100,y,5,JADE,zorder=4)
        c.text(x+dx+80,y,f"{val:.1f}%",18,JADE,True,"right")
        c.text(x+dx+191,y,f"{ref:.1f}%",18,LABEL,False,"right")
    markers = m.pivot(index="gene",columns="group",values="pct_detected")
    joint = j.pivot(index="event",columns="group",values="pct_detected")
    items = ["KLRB1","IL7R","KIT_and_IL7R","RORC","NCR2","TBX21_and_IFNG",
             "TRDC","TRDC_and_TRGCany_and_CD3any","GNLY","EOMES"]
    for i,k in enumerate(items):
        values = (joint if "_" in k else markers).loc[k]
        name = {2:"KIT + IL7R",5:"TBX21 + IFNG",7:"TRDC + TRGC + CD3"}.get(i, k)
        row(263+46*i,name,values["10"],values["other"])
    for i,(k,name) in enumerate(zip(SIGNAL+["signal_any","epi_any","both"],
                                      SIGNAL+["三者任一","上皮参照任一","两组共检"])):
        row(263+46*i,name,a.at[k,"target_pct"],a.at[k,"matched_pct"],True)
    c.line(855,535,1544,535)
    c.text(855,576,"T/NK 内相对构成",23,INK,True)
    c.text(855,627,f"ΔCLR  +{p.median_delta_clr_tumor_minus_normal:.2f}      9/10 对上升      BH q = {p.q_bh:.4f}",24,RED,True)
    c.text(855,674,"正常组 5/10、肿瘤组 2/10 的样本中该簇不足 5 个细胞。",19,LABEL)
    c.line(56,736,1544,736)
    c.text(56,775,"实心点为簇 10，空心点为参照。左图与其余 39,660 个 T/NK 比较，加号表示同细胞共检。TRGC 取 1 或 2，CD3 取 D、E 或 G。",19,LABEL)
    c.text(56,818,"右图为每个目标细胞在同样本中匹配 20 个总 UMI 最接近的其他 T/NK。上皮参照取 EPCAM、KRT8、KRT18 或 KRT19。",19,LABEL)
    c.text(56,861,"检出率差不能估计环境 RNA 污染比例。ΔCLR 为 10 对手术样本中肿瘤减远端正常肺的中位差，12 个保留亚簇一起校正。",19,LABEL)
    c.save("ilc_review")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check-only", action="store_true", help="只读核对汇总，无需私有数据")
    mode.add_argument("--plot-only", action="store_true", help="从汇总重绘")
    args = parser.parse_args()
    if not (args.check_only or args.plot_only):
        import anndata as ad
        obj = ad.read_h5ad(ROOT / "data/processed/adata_tnk.h5ad")
        matched_controls(obj)
        rare_sensitivity(obj.obs)
    tables = verify()
    if not args.check_only:
        plot(*tables)
