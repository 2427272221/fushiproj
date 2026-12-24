"""任务 9。复用任务 8 未校正 PCA，计算 CD8 候选并集及收紧子集上的扩散拟时序。"""
from pathlib import Path
import json

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats
from scipy.sparse.csgraph import connected_components
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "results/tables"
LOC = ROOT / "data/interim/09_local"
FIG = ROOT / "results/figures"
GENES = "GZMK GZMB ZNF683 ITGA1 ITGAE LAG3 PDCD1 HAVCR2 TOX TCF7 IL7R".split()
KEY = "leiden_tnk_uncorrected_r0p8"


def table(name, df):
    df.to_csv(TAB / ("09_" + name + ".csv"), index=False, float_format="%.12g")


def prepare():
    """复用已定版的逐细胞编号。并集只计一次，同时保留来源与交叉证据。"""
    LOC.mkdir(parents=True, exist_ok=True)
    a = ad.read_h5ad(ROOT / "data/processed/adata_tnk.h5ad")
    assert a.shape == (39861, 29634) and a.obs_names.is_unique and a.var_names.is_unique
    assert a.uns["tnk_decision"]["selected_space"] == "uncorrected"
    par = a.uns["tnk_neighbors_uncorrected"]["params"]
    assert (par["n_pcs"], par["n_neighbors"], par["metric"], par["method"], par["use_rep"]) == (20,15,"euclidean","umap","X_pca_tnk")
    q = a.obs[KEY].astype(int)
    orig = a.obs.original_cluster.astype(int)
    gates = a.layers["counts"][:, a.var_names.get_indexer(["CD3D","CD8A","CD8B"])].toarray() > 0
    cd8 = gates[:,0] & (gates[:,1] | gates[:,2])
    keep = orig.eq(1) | q.isin([3,5]) | (q.eq(4) & cd8)
    strict = (q.eq(3) & (orig.eq(1) | cd8)) | q.eq(5) | (q.eq(4) & cd8)
    assert orig.eq(1).sum()==10958 and q.eq(3).sum()==4196 and q.eq(5).sum()==3362
    assert (~strict | keep).all()
    obs = a.obs.loc[keep, ["Sample","Sample_Origin","patient","original_cluster"]].copy()
    obs["cluster"] = q[keep].to_numpy()
    obs["cd8_evidence"] = cd8[keep]
    obs["strict"] = strict[keep].to_numpy()
    assert len(obs)==10958 + ((orig!=1) & (q.isin([3,5]) | (q.eq(4) & cd8))).sum()
    assert obs.Sample.nunique()==26 and set(obs.Sample_Origin.astype(str))=={"nLung","tLung","tL/B"}
    audit=pd.DataFrame(dict(original_cluster=orig,cluster=q,origin=a.obs.Sample_Origin.astype(str),
                            cd8_gate=cd8,included=keep,strict=strict)).value_counts().rename("n").reset_index()
    assert audit.n.sum()==39861 and audit.loc[audit.included,"n"].sum()==len(obs)
    table("subset_counts",audit.sort_values(list(audit.columns[:-1])))
    x=ad.AnnData(a.X[keep.to_numpy()].tocsr(),obs=obs,var=pd.DataFrame(index=a.var_names))
    x.obsm["X_pca_tnk"]=a.obsm["X_pca_tnk"][keep,:20].copy()
    assert x.obs_names.equals(a.obs_names[keep]) and np.isfinite(x.obsm["X_pca_tnk"]).all()
    return x


def root_pool(x, opposite=False):
    """在相应亚簇内取端点标记分位数，以样本等权的 PCA 质心选真实细胞。"""
    arr=x[:,["GZMK","ZNF683","LAG3"]].X.toarray()
    q=x.obs.cluster.to_numpy()
    mask=(q==(5 if opposite else 3)) & x.obs.strict.to_numpy()
    thr=np.quantile(arr[mask],[.25,.50,.75],axis=0)
    eff,res,lag=arr.T
    if opposite:
        pool=mask & (res>=thr[2,1]) & (res>0) & (eff<=thr[1,0])
    else:
        pool=mask & (eff>=thr[2,0]) & (eff>0) & (res<=thr[1,1]) & (lag<=thr[1,2])
    sample=x.obs.Sample.astype(str).to_numpy()
    pc=x.obsm["X_pca_tnk"]
    samples=np.unique(sample[pool])
    assert len(samples)>=3
    center=np.mean([pc[pool & (sample==s)].mean(0) for s in samples],axis=0)
    candidates=np.flatnonzero(pool)
    order=candidates[np.argsort(np.linalg.norm(pc[candidates]-center,axis=1),kind="stable")]
    return order,dict(n_pool=int(pool.sum()),samples=len(samples),quartiles=thr.tolist(),
                      root_markers=arr[order[0]].tolist(), root_cluster=int(q[order[0]]))


def trajectory(x, cohort="main"):
    """在子集 20 PC 上重建 15 近邻，并检查图连通性后调用 Scanpy DPT。"""
    sc.pp.neighbors(x,use_rep="X_pca_tnk",n_pcs=20,n_neighbors=15,metric="euclidean",method="umap",random_state=0)
    graph=x.obsp["connectivities"]
    nc,comp=connected_components(graph,directed=False)
    sizes=np.bincount(comp)
    # 不给跨连通分量的细胞拼接拟时序。出现分离时仅在最大分量定根并记录覆盖。
    x.obs["component"]=comp
    x.obs["in_dpt"]=comp==sizes.argmax()
    y=x if nc==1 else x[x.obs.in_dpt].copy()
    assert y.n_obs>=10
    sc.tl.diffmap(y,n_comps=15,random_state=0)
    order,eff=root_pool(y)
    rev,res=root_pool(y,True)
    sample=y.obs.Sample.astype(str).to_numpy()
    alt=order[sample[order]!=sample[order[0]]][0]
    meta=dict(n=x.n_obs,components=sorted(sizes.astype(int).tolist(),reverse=True),
              effector=eff,resident=res)
    rootlog=[]
    for col,ix in [("dpt",order[0]),("dpt_same_end",alt),("dpt_opposite",rev[0])]:
        y.uns["iroot"]=int(ix)
        sc.tl.dpt(y,n_dcs=10,n_branchings=0)
        t=y.obs.dpt_pseudotime.astype(float)
        assert np.isfinite(t).all() and t.iloc[ix]==0 and np.isclose(t.max(),1)
        x.obs[col]=t.reindex(x.obs_names)
        rootlog.append(dict(run=cohort,root=col,barcode=y.obs_names[ix],
                            sample=sample[ix],cluster=int(y.obs.cluster.iloc[ix])))
    pd.DataFrame(rootlog).to_csv(LOC/(cohort+"_roots.csv"),index=False)
    meta["same_rho"]=float(x.obs.dpt.corr(x.obs.dpt_same_end,method="spearman"))
    meta["opposite_rho"]=float(x.obs.dpt.corr(x.obs.dpt_opposite,method="spearman"))
    if cohort=="main":
        sc.tl.umap(x,min_dist=.5,spread=1,maxiter=200,random_state=0)
    return meta


def corr_genes(x,t):
    """稀疏列的零值共享平均秩；仅非恒定基因进入统一 BH 家族。"""
    m=x.X.tocsc(copy=True)
    m.eliminate_zeros()
    assert (m.data>=0).all()
    n=len(t)
    rt=stats.rankdata(t).astype(float)
    rt-=rt.mean()
    norm=np.linalg.norm(rt)
    rows=[]
    for i,g in enumerate(x.var_names):
        lo,hi=m.indptr[i:i+2]
        v=m.data[lo:hi]
        k=len(v)
        if not k: continue
        ix=m.indices[lo:hi]
        z=n-k
        delta=stats.rankdata(v.astype(np.float64)).astype(np.float64) + z - (z+1)/2
        ss=(delta@delta)-(delta.sum()**2)/n
        if ss<=0: continue
        rho=float(np.clip((rt[ix]@delta)/(norm*np.sqrt(ss)),-1,1))
        rows.append((g,k,rho))
    df=pd.DataFrame(rows,columns=["gene","n_detected","rho"])
    rho=df.rho.to_numpy()
    df["p_cell"]=2*stats.t.sf(np.abs(rho)*np.sqrt((n-2)/np.maximum(1-rho*rho,1e-30)),df=n-2)
    df["q_bh_cell"]=multipletests(df.p_cell,method="fdr_bh")[1]
    df["n_cells"]=n
    for g in GENES:
        direct=stats.spearmanr(x[:,g].X.toarray().ravel().astype(np.float64),t.astype(np.float64))
        r=df.set_index("gene").loc[g]
        np.testing.assert_allclose(r.rho,direct.statistic,atol=1e-10)
        np.testing.assert_allclose(r.p_cell,direct.pvalue,rtol=1e-6,atol=1e-100)
    table("gene_spearman",df.sort_values("rho",ascending=False))
    return df


def paired(o):
    """按样本取中位数，再按患者配对；个体明细只写入本机。"""
    summary=o.groupby(["Sample","patient","Sample_Origin"],observed=True).dpt.agg(["median","count"]).reset_index()
    summary.to_csv(LOC/"sample_medians.csv",index=False)
    wide=summary.loc[summary.Sample_Origin.isin(["tLung","nLung"])].pivot(index="patient",columns="Sample_Origin",values="median").dropna()
    assert len(wide)==10
    # 若本机有任务 7 的已核对配对表，独立对照每一侧的样本。
    ref=TAB/"07_patient_pairs.csv"
    if ref.exists():
        p=pd.read_csv(ref).set_index("patient").sort_index()
        names=summary[summary.Sample_Origin.isin(["tLung","nLung"])].pivot(index="patient",columns="Sample_Origin",values="Sample").loc[p.index]
        assert set(wide.index)==set(p.index) and (names.nLung.astype(str)==p.normal).all() and (names.tLung.astype(str)==p.tumor).all()
    delta=wide.tLung-wide.nLung
    w=stats.wilcoxon(delta,method="auto" if (delta==0).any() else "exact")
    from itertools import product
    ranks=stats.rankdata(abs(delta))
    if (delta!=0).all():
        wplus=np.dot(ranks,delta>0)
        null=np.array(list(product([0,1],repeat=len(delta))))@ranks
        exact=np.mean(abs(null-ranks.sum()/2)>=abs(wplus-ranks.sum()/2))
        np.testing.assert_allclose(w.pvalue,exact)
    wide.to_csv(LOC/"paired.csv")
    out=dict(n_pairs=len(wide),normal_median=float(wide.nLung.median()),tumor_median=float(wide.tLung.median()),
             median_delta=float(delta.median()),n_up=int((delta>0).sum()),W=float(w.statistic),p=float(w.pvalue))
    table("paired_summary",pd.DataFrame([out]))
    return out


def run():
    x=prepare()
    main=trajectory(x)
    z=x[x.obs.strict].copy()
    tight=trajectory(z,"strict")
    overlap=x.obs.dpt.reindex(z.obs_names)
    tight["shared_rho"]=float(overlap.corr(z.obs.dpt,method="spearman"))
    tight["shared_n"]=int((overlap.notna() & z.obs.dpt.notna()).sum())
    focus=z[z.obs.cluster.isin([3,5])].copy()
    focus_meta=trajectory(focus,"focus")
    focus_meta["shared_rho"]=float(x.obs.dpt.reindex(focus.obs_names).corr(focus.obs.dpt,method="spearman"))
    rows=[]
    for name,cohort in [("main",x),("strict",z),("focus_3_5",focus)]:
        for group,frame in cohort.obs.groupby("cluster",observed=True):
            rows.append(dict(cohort=name,cluster=int(group),n=len(frame),
                             **{key:frame[key].median() for key in ("dpt","dpt_same_end","dpt_opposite")}))
    table("root_sensitivity",pd.DataFrame(rows))
    o=x.obs.copy()
    o["strict_dpt"]=z.obs.dpt.reindex(o.index)
    o["u1"],o["u2"]=x.obsm["X_umap"].T
    for i,g in enumerate(GENES):
        o[g]=x[:,g].X.toarray().ravel()
    o.to_csv(LOC/"cells.csv.gz")
    valid=o.dpt.notna().to_numpy()
    v=o.loc[valid].copy()
    v["bin"]=np.minimum((v.dpt*20).astype(int),19)
    v["quantile"]=pd.qcut(v.dpt,20,labels=False,duplicates="drop")
    df=corr_genes(x[valid],v.dpt.to_numpy())
    p=paired(v)
    groups=v.groupby("cluster",observed=True)
    dist=groups.dpt.agg(n="size",median="median",q25=lambda t:t.quantile(.25),q75=lambda t:t.quantile(.75)).reset_index()
    table("cluster_dpt",dist)
    bins=v.groupby("bin").size().reindex(range(20),fill_value=0).rename("n").to_frame()
    for origin in ("nLung","tLung","tL/B"):
        bins[origin]=v.loc[v.Sample_Origin.eq(origin)].groupby("bin").size().reindex(bins.index,fill_value=0)
    assert np.array_equal(bins.iloc[:,1:4].sum(axis=1),bins.n)
    bins["surgical_tumor_fraction"]=bins.tLung/(bins.nLung+bins.tLung)
    bins["all_tumor_fraction"]=(bins.tLung+bins["tL/B"])/bins.n
    bins["n_samples"]=v.groupby("bin").Sample.nunique().reindex(bins.index,fill_value=0)
    for c in (3,4,5):
        bins["c"+str(c)]=v.loc[v.cluster.eq(c)].groupby("bin").size().reindex(bins.index,fill_value=0)
    table("equal_width_bins",bins.reset_index())
    trend=v.groupby("quantile").agg(n=("dpt","size"),dpt=("dpt","median"),**{g:(g,"mean") for g in GENES}).reset_index()
    table("marker_trends",trend)
    e=x.obsp["connectivities"].tocoo()
    k=(e.row<e.col)&valid[e.row]&valid[e.col]
    d=x.obs.dpt.to_numpy()
    jump=np.abs(d[e.row[k]]-d[e.col[k]])
    h3=bins.c3/bins.c3.sum()
    h5=bins.c5/bins.c5.sum()
    meta=dict(main=main,strict=tight,focus=focus_meta,paired=p,n_genes=len(df),n_valid=len(v),
              hist_overlap_3_5=float(np.minimum(h3,h5).sum()),edge_delta_median=float(np.median(jump)),
              edge_delta_q95=float(np.quantile(jump,.95)),
              direct_edges_3_5=int((((o.cluster.to_numpy()[e.row[k]]==3)&(o.cluster.to_numpy()[e.col[k]]==5))|
                                    ((o.cluster.to_numpy()[e.row[k]]==5)&(o.cluster.to_numpy()[e.col[k]]==3))).sum()))
    (TAB/"09_trajectory_summary.json").write_text(json.dumps(meta,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(meta,ensure_ascii=False,indent=2),flush=True)
    return meta


if __name__=="__main__":
    run()
