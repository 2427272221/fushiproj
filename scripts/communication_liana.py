"""任务 10。在固定的任务 7 人工大类上运行 LIANA，保存三组完整排序。"""
from pathlib import Path
from importlib.metadata import version
import hashlib, json, gc
import anndata as ad
import h5py
import numpy as np
import pandas as pd
import liana as li

ROOT=Path(__file__).resolve().parents[1]
TAB=ROOT/"results/tables"
FIG=ROOT/"results/figures"
LOCAL=ROOT/"data/interim/10_local"
GROUPS=["all","tumor","normal"]
KEY=["source","target","ligand","receptor"]
ALIASES={"FIGF":"VEGFD"}  # 人类 NCBI Gene 2277。输入为旧名，LIANA 资源使用现名。
PARAMS=dict(expr_prop=.10,min_cells=5,n_perms=None,consensus_opts=["Magnitude"],
            aggregate_method="rra",use_raw=False,n_jobs=1,seed=0)
TYPES={"CD4_T":[0],"CD8_T":[1],"NK_T_mixed":[3],"Treg":[9],"B_lineage":[7,15],
       "Macrophage":[2,4,16],"Inflam_mono":[8],"DC":[12,22],"Mast":[11],"Tumor_epi":[5],
       "AT2":[6],"AT1":[18],"Airway_epi":[17,20],"Stromal":[10,19],
       "Endothelial":[14,21],"Cycling":[13]}
DISPLAY=["CD4 T","CD8 细胞毒 T","NK/细胞毒 T 混合簇","Treg","B 谱系","巨噬细胞","炎症单核细胞",
         "树突状细胞","肥大细胞","肿瘤上皮（工作注释）","AT2","AT1","气道上皮","间质（成纤维/平滑肌）","内皮细胞","增殖状态（跨谱系）"]
def save(df,name):
    df.to_csv(TAB/("10_"+name),index=False,float_format="%.11g",
              compression={"method":"gzip","mtime":0} if name.endswith(".gz") else None)
def resources():
    frames=[]
    for name in ["cellphonedb","consensus"]:
        res=li.rs.select_resource(name)[["ligand","receptor"]].drop_duplicates()
        frames.append(res.assign(resource=name))
    res=pd.concat(frames).groupby(["ligand","receptor"],as_index=False).resource.agg("|".join)
    return res
def load():
    LOCAL.mkdir(exist_ok=True,parents=True)
    TAB.mkdir(exist_ok=True,parents=True)
    src=ROOT/"data/processed/adata_annotated.h5ad"
    with h5py.File(src) as f:
        obs=ad.io.read_elem(f["obs"])
        names=ad.io.read_elem(f["var"]).index
        X=ad.io.read_elem(f["X"]).tocsr()
        assert X.shape==(96699,29634) and names.is_unique and obs.index.is_unique
        # 只替换分析副本的列名。若两个符号同时存在则停止，避免重复或误合并表达量。
        for old,new in ALIASES.items():
            assert old in names and new not in names
        names=pd.Index([ALIASES.get(g,g) for g in names],name=names.name)
        assert names.is_unique
        # 核对原始计数与 log1p(CP10k)，同时保留零值。
        c=ad.io.sparse_dataset(f["layers/counts"])
        pick=np.linspace(0,X.shape[0]-1,71,dtype=int)
        raw=c[pick,:].toarray()
        np.testing.assert_allclose(X[pick,:].toarray(),np.log1p(raw*10000./raw.sum(1)[:,None]),rtol=2e-5,atol=2e-5)
    ids=obs.leiden.astype(int);keep=ids.lt(23)
    assert keep.equals(obs.include_in_major_stats.astype(bool))
    assert sorted(i for group in TYPES.values() for i in group)==list(range(23))
    o=obs.loc[keep,["Sample","Sample_Origin"]].astype(str).copy()
    o["kind"]=pd.Categorical(ids[keep].map({i:k for k,cs in TYPES.items() for i in cs}),categories=list(TYPES))
    o["arm"]=np.where(o.Sample_Origin.eq("nLung"),"normal","tumor")
    assert o.kind.notna().all() and keep.sum()==96595
    a=ad.AnnData(X=X[keep.to_numpy()],obs=o,var=pd.DataFrame(index=names))
    del X
    with h5py.File(ROOT/"data/processed/adata_tnk.h5ad") as f:
        tn=ad.io.read_elem(f["obs"])
    m=tn[["Sample","Sample_Origin","patient"]].astype(str).drop_duplicates().set_index("Sample")
    assert m.index.is_unique and set(o.Sample)==set(m.index)
    assert o.Sample.map(m.Sample_Origin).equals(o.Sample_Origin)
    a.obs["patient"]=o.Sample.map(m.patient)
    a.obs["nk8"]=tn.tnk_subtype_r0p8.astype(str).reindex(o.index).fillna("").map(
        lambda t:"NK_CD56dim" if t.startswith("CD56dim NK") else "NK_cytotoxic" if t.startswith("细胞毒 NK") else "")
    assert a.obs.nk8.value_counts().get("NK_CD56dim")==5197 and a.obs.nk8.value_counts().get("NK_cytotoxic")==3086
    coverage=o.groupby(["arm","kind"],observed=True).agg(cells=("kind","size"),samples=("Sample","nunique")).reset_index()
    assert o.groupby("arm").size().to_dict()==dict(normal=41988,tumor=54607)
    assert o.groupby("arm").Sample.nunique().to_dict()==dict(normal=11,tumor=15)
    assert o.drop_duplicates("Sample").Sample_Origin.value_counts().to_dict()=={"tLung":11,"nLung":11,"tL/B":4}
    save(coverage,"coverage.csv")
    save(pd.DataFrame({"kind":list(TYPES),"label":DISPLAY,"clusters":[",".join(map(str,i)) for i in TYPES.values()]}),"groups.csv")
    local_ref=TAB/"07_sample_proportions.csv"
    if local_ref.exists():
        ref=pd.read_csv(local_ref).query("level=='broad'").pivot(index="sample",columns="cell_type",values="count")
        actual=pd.crosstab(o.Sample,o.kind).rename(columns=dict(zip(TYPES,DISPLAY)))
        assert actual.shape==ref.shape==(26,16)
        np.testing.assert_array_equal(actual.loc[ref.index,ref.columns],ref)
    return a

def run_network(a,res,group):
    mask=a.obs.arm.eq(group).to_numpy() if group!="all" else np.ones(len(a),dtype=bool)
    x=ad.AnnData(a.X[mask],obs=a.obs.loc[mask,["kind"]].copy(),var=pd.DataFrame(index=a.var_names))
    print(f"LIANA {group}: {x.shape}, {x.obs.kind.nunique()} 类",flush=True)
    d=li.mt.rank_aggregate(x,groupby="kind",resource=res[["ligand","receptor"]].copy(),
                          inplace=False,**PARAMS)
    print(group,d.shape,list(d.columns),flush=True)
    # 正式 ID 保留完整复合物。LIANA 可能同时返回限制性亚基。
    d=d.rename(columns={"ligand":"limiting_ligand","receptor":"limiting_receptor",
                        "ligand_complex":"ligand","receptor_complex":"receptor"})
    assert not d.duplicated(KEY).any() and d.magnitude_rank.between(0,1).all()
    d=d.merge(res,on=["ligand","receptor"],how="left",validate="many_to_one")
    assert d.resource.notna().all()
    d["rank_position"]=d.magnitude_rank.rank(method="min").astype(int)
    d["rank_percentile"]=d.rank_position/len(d)
    save(d.sort_values(["magnitude_rank",*KEY]),f"network_{group}.csv.gz")
    return dict(n_cells=x.n_obs,n_samples=a.obs.loc[mask,"Sample"].nunique(),n_rows=len(d),
                n_lr=d[["ligand","receptor"]].drop_duplicates().shape[0],columns=d.columns.tolist())
def main():
    res=resources()
    a=load()
    stats={}
    for group in GROUPS:
        stats[group]=run_network(a,res,group)
        gc.collect()
    meta={"versions":{p:version(p) for p in ["liana","anndata","scanpy","numpy","pandas","scipy","mudata"]},
          "gene_aliases":ALIASES,"liana_parameters":PARAMS,
          "resource_n":len(res),"resource_sources":res.resource.value_counts().to_dict(),
          "resource_sha256":hashlib.sha256(res.to_csv(index=False,lineterminator="\n").encode()).hexdigest(),"runs":stats}
    (TAB/"10_run.json").write_text(json.dumps(meta,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
    print(json.dumps(stats,ensure_ascii=False),flush=True)
if __name__=="__main__":
    main()
