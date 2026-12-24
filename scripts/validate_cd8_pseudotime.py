"""任务 9 交付核对。只发布汇总数值，个体级表和条码留在本机。"""
import base64
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon
from cd8_pseudotime import LOC, TAB, FIG, ROOT, GENES,table


def check():
    o=pd.read_csv(LOC/"cells.csv.gz",index_col=0)
    v=o.dropna(subset=["dpt"])
    s=json.loads((TAB/"09_trajectory_summary.json").read_text(encoding="utf8"))
    assert o.index.is_unique and len(v)==len(o)==14229 and v.strict.sum()==9325
    np.testing.assert_array_equal(v.groupby("Sample_Origin").size().reindex(["nLung","tLung","tL/B"]),[6163,6708,1358])
    assert v.Sample.nunique()==26 and v.patient.nunique()==16
    ac=pd.read_csv(TAB/"09_subset_counts.csv")
    assert ac.n.sum()==39861 and ac.loc[ac.included,"n"].sum()==len(o)
    assert ac.loc[ac.cluster.eq(4)&ac.cd8_gate,"n"].sum()==2715
    # 写出等权样本内的相关方向及收紧子集的相关，仅作描述。
    out=[]
    for g in GENES:
        by=[spearmanr(frame[g],frame.dpt).statistic for _,frame in v.groupby("Sample") if frame[g].nunique()>1]
        z=v.loc[v.strict]
        out.append(dict(gene=g,main_rho=spearmanr(v[g],v.dpt).statistic,
                        strict_rho=spearmanr(z[g],z.strict_dpt).statistic,n_samples=len(by),
                        median_within_sample_rho=np.median(by),samples_positive=sum(r>0 for r in by)))
    desc=pd.DataFrame(out)
    genes=pd.read_csv(TAB/"09_gene_spearman.csv")
    assert genes.gene.is_unique and len(genes)==s["n_genes"]
    np.testing.assert_allclose(genes.set_index("gene").loc[GENES,"rho"],desc.main_rho,atol=1e-6)
    idx=np.argsort(genes.p_cell.to_numpy())
    bh=np.minimum.accumulate((genes.p_cell.to_numpy()[idx]*len(idx)/np.arange(1,len(idx)+1))[::-1])[::-1].clip(0,1)
    np.testing.assert_allclose(bh,genes.q_bh_cell.to_numpy()[idx],rtol=1e-8,atol=1e-290)
    table("marker_sensitivity",desc)
    bins=pd.read_csv(TAB/"09_equal_width_bins.csv"); assert bins.n.sum()==len(v)
    assert np.array_equal(bins.n,bins[["nLung","tLung","tL/B"]].sum(axis=1))
    bins2=pd.read_csv(TAB/"09_marker_trends.csv"); assert bins2.n.sum()==len(v)
    assert np.diff(bins2.dpt).min()>0 and len(bins2)==20
    w=v[v.Sample_Origin.isin(["tLung","nLung"])].groupby(["patient","Sample_Origin","Sample"]).dpt.median().reset_index()
    wide=w.pivot(index="patient",columns="Sample_Origin",values="dpt").dropna()
    d=wide.tLung-wide.nLung
    assert len(d)==10 and (d<0).sum()==8
    np.testing.assert_allclose([d.median(),wilcoxon(d,method="exact").pvalue],
                               [s["paired"]["median_delta"],s["paired"]["p"]])
    for key,meta in [("dpt_same_end","same_rho"),("dpt_opposite","opposite_rho")]:
        np.testing.assert_allclose(spearmanr(v.dpt,v[key]).statistic,s["main"][meta])
    nb=json.loads((ROOT/"notebooks/09_cd8_pseudotime.ipynb").read_text(encoding="utf8"))
    outputs=[out for c in nb["cells"] if c["cell_type"]=="code" for out in c["outputs"]]
    assert all(c["execution_count"] is not None for c in nb["cells"] if c["cell_type"]=="code")
    assert not any(out["output_type"]=="error" for out in outputs)
    images=[base64.b64decode(out["data"]["image/png"]) for out in outputs if "image/png" in out.get("data",{})]
    assert images==[(FIG/name).read_bytes() for name in
                    ["09_dpt_umap.png","09_marker_trends.png","09_dpt_distributions.png","09_all_subclusters.png"]]
    print("通过：来源、样本、分箱、换根、配对、基因 BH 及四幅内嵌图。")


if __name__=="__main__":
    check()
