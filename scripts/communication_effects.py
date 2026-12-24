"""任务 10。预设信号覆盖、按样本等权的表达效应及 NK 亚型辅助核对。"""
from functools import lru_cache
import warnings
import numpy as np
import pandas as pd
from communication_liana import TAB,TYPES,KEY,GROUPS,load,resources,save

SEND=["Tumor_epi","Macrophage"]
DIR={"TGFB":[(s,"Treg") for s in SEND],
     "CXCR3":[(s,t) for s in SEND for t in ["CD4_T","CD8_T","Treg"]],
     "CCR5":[("CD8_T","Macrophage"),("NK_T_mixed","Macrophage"),*((s,"Treg") for s in SEND)],
     "PD1":[(s,t) for s in SEND for t in ["CD8_T","Treg"]],
     "NKG2A":[(s,"NK_T_mixed") for s in SEND],
     "IL10":[*((s,"Treg") for s in SEND),("Treg","Macrophage")],
     "VEGF":[(s,"Endothelial") for s in SEND]}
def family(l,r):
    L=set(l.split("_")); R=set(r.split("_"))
    for name,lig,rec in [("TGFB",{"TGFB1","TGFB2","TGFB3"},{"TGFBR1","TGFBR2"}),
                         ("CXCR3",{"CXCL9","CXCL10","CXCL11"},{"CXCR3"}),("CCR5",{"CCL5"},{"CCR5"}),
                         ("PD1",{"CD274"},{"PDCD1"}),("NKG2A",{"HLA-E"},{"KLRC1"}),
                         ("IL10",{"IL10"},{"IL10RA","IL10RB"}),
                         ("VEGF",{"VEGFA","VEGFB","VEGFC","FIGF","VEGFD"},{"FLT1","KDR","FLT4"})]:
        if L&lig and R&rec:return name
    return ""
def focus_rows(res):
    records=[]
    pairs=set(map(tuple,res[["ligand","receptor"]].to_numpy()))
    canonical=[(g,"TGFBR1_TGFBR2") for g in ["TGFB1","TGFB2","TGFB3"]]+[(g,"CXCR3") for g in ["CXCL9","CXCL10","CXCL11"]]+[("CCL5","CCR5"),("CD274","PDCD1"),("HLA-E","KLRC1_KLRD1"),("IL10","IL10RA_IL10RB"),("VEGFA","KDR"),("VEGFB","FLT1"),("VEGFC","FLT4")]
    for l,r in sorted(pairs|set(canonical)):
        fam=family(l,r)
        if fam:
            for s,t in DIR[fam]: records.append((s,t,l,r,fam))
    return pd.DataFrame(records,columns=KEY+["family"])

class Expression:
    """各亚基仅在同一组织内配对；必须亚基取最小值，不把缺失细胞群置零。"""
    def __init__(self,a,res):
        o=a.obs
        self.samples=sorted(o.Sample.unique())
        self.names=list(a.var_names)
        genes=sorted({g for k in ["ligand","receptor"] for c in res[k].unique() for g in c.split("_")}|{"B2M","KLRD1","KLRC1","HLA-E"})
        available=set(self.names)
        self.genes=[g for g in genes if g in available]
        pos=a.var_names.get_indexer(self.genes)
        self.gi={g:i for i,g in enumerate(self.genes)}
        X=a.X[:,pos].tocsr()
        sm=o.drop_duplicates("Sample").set_index("Sample")
        self.normal=np.array([self.samples.index(s) for s in self.samples if sm.at[s,"arm"]=="normal"])
        self.tumor=np.array([self.samples.index(s) for s in self.samples if sm.at[s,"arm"]=="tumor"])
        m=sm.reset_index().query("Sample_Origin in ['nLung','tLung']").pivot(index="patient",columns="Sample_Origin",values="Sample").dropna()
        assert len(m)==10
        self.pn=np.array([self.samples.index(s) for s in m.nLung])
        self.pt=np.array([self.samples.index(s) for s in m.tLung])
        self.means={};self.props={}
        coverage=[]
        joint=[]
        for t in list(TYPES)+["NK_CD56dim","NK_cytotoxic"]:
            ix=np.flatnonzero((o.kind if t in TYPES else o.nk8).eq(t).to_numpy())
            mat=X[ix]; sub=o.iloc[ix]
            means=[];props=[]
            for g in self.samples+GROUPS:
                mask=sub.Sample.eq(g).to_numpy() if g in self.samples else (np.ones(len(sub),bool) if g=="all" else sub.arm.eq(g).to_numpy())
                n=int(mask.sum())
                if n>=5:
                    chunk=mat[mask]
                    means.append(np.asarray(chunk.sum(axis=0,dtype=np.float64)).ravel()/n)
                    props.append(np.asarray((chunk>0).sum(axis=0)).ravel()/n)
                else:
                    means.append(np.full(len(pos),np.nan));props.append(means[-1])
                if g in GROUPS:
                    coverage.append(dict(group=g,kind=t,cells=n))
                    # 同一细胞的共检出只作质量核对，独立于各亚基分别过门。
                    tests = []
                    if t in SEND:
                        tests.append(["HLA-E","B2M"])
                    if t in ["NK_T_mixed","NK_CD56dim","NK_cytotoxic"]:
                        tests.append(["KLRC1","KLRD1"])
                    if t in ["Treg","Macrophage"]:
                        tests.extend([["TGFBR1","TGFBR2"],["IL10RA","IL10RB"]])
                    for genes in tests:
                        if all(gene in self.gi for gene in genes) and n>=5:
                            joint_n=int((chunk[:,[self.gi[k] for k in genes]].toarray()>0).all(axis=1).sum())
                            joint.append(dict(group=g,kind=t,complex="_".join(genes),
                                              cells=n,co_detected=joint_n,co_prop=joint_n/n))
            self.means[t]=np.array(means); self.props[t]=np.array(props)
        self.coverage=pd.DataFrame(coverage)
        self.joint=pd.DataFrame(joint)
    @lru_cache(maxsize=None)
    def complex(self,t,c):
        genes=c.split("_")
        if not all(g in self.gi for g in genes):
            z=np.full(len(self.samples)+3,np.nan)
            return z,z[-3:]
        ix=[self.gi[g] for g in genes]
        return self.means[t][:,ix].min(axis=1), self.props[t][-3:,ix].min(axis=1)
    def enrich(self,d):
        frames=[]
        for (s,t),f in d.groupby(["source","target"],sort=False,observed=True):
            f=f.copy()
            lm=np.stack([self.complex(s,g)[0] for g in f.ligand]); rm=np.stack([self.complex(t,g)[0] for g in f.receptor])
            lp=np.stack([self.complex(s,g)[1] for g in f.ligand]); rp=np.stack([self.complex(t,g)[1] for g in f.receptor])
            score=np.sqrt(lm*rm)
            diff=score[:,self.pt]-score[:,self.pn]
            n=np.isfinite(diff).sum(axis=1)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore",RuntimeWarning)
                f["paired_delta"]=np.nanmedian(diff,axis=1)
                for label,idx in [("tumor",self.tumor),("normal",self.normal)]:
                    f[label+"_median"]=np.nanmedian(score[:,idx],axis=1)
                    f[label+"_n_samples"]=np.isfinite(score[:,idx]).sum(axis=1)
            f["n_pairs"]=n;f["pairs_up"]=(diff>0).sum(axis=1);f["pairs_down"]=(diff<0).sum(axis=1)
            for i,g in enumerate(GROUPS):
                f[g+"_score"]=score[:,-3+i]
                f[g+"_ligand_prop"]=lp[:,i];f[g+"_receptor_prop"]=rp[:,i]
            frames.append(f)
        return pd.concat(frames,ignore_index=True)

def run():
    a=load();res=resources();focus=focus_rows(res)
    e=Expression(a,pd.concat([res,focus[["ligand","receptor"]]]));del a
    save(e.joint,"complex_detection.csv")
    links=None
    for group in GROUPS:
        raw=pd.read_csv(TAB/f"10_network_{group}.csv.gz")
        z=raw[KEY+["magnitude_rank","rank_position"]].rename(columns={"magnitude_rank":group+"_magnitude_rank","rank_position":group+"_rank"})
        links=z if links is None else links.merge(z,on=KEY,how="outer",validate="one_to_one")
    d=links.merge(focus,on=KEY,how="outer",validate="one_to_one").merge(res,on=["ligand","receptor"],how="left",validate="many_to_one")
    d=e.enrich(d)
    for group in GROUPS:
        # LIANA 的实测返回与辅助的最弱亚基比例均保留，绝不把缺失的名次填零。
        called=d[group+"_rank"].notna()
        d[group+"_status"]=np.select(
            [d.resource.isna(),d[group+"_score"].isna(),called,
             (d[group+"_ligand_prop"]<.10)|(d[group+"_receptor_prop"]<.10)],
            ["not_in_resource","missing_input","called","below_expression_gate"],default="not_returned")
    common=d.tumor_rank.notna() & d.normal_rank.notna()
    d["arm_coverage"]=np.select([common,d.tumor_rank.notna(),d.normal_rank.notna()],["both","tumor_only","normal_only"],default="neither")
    inter=d.loc[d[[g+"_rank" for g in GROUPS]].notna().any(axis=1)].copy()
    eligible=inter.n_pairs.ge(5)
    inter["abs_effect_rank"]=inter.paired_delta.abs().where(eligible).rank(method="min",ascending=False)
    inter["common_abs_effect_rank"]=inter.paired_delta.abs().where(common.reindex(inter.index) & eligible).rank(method="min",ascending=False)
    save(inter.drop(columns="family").sort_values(["abs_effect_rank",*KEY]),"differential.csv.gz")
    f=d[d.family.notna()].copy()
    assert set(f.family)==set(DIR) and not f.duplicated(KEY).any()
    save(f.merge(inter[KEY+["abs_effect_rank","common_abs_effect_rank"]],on=KEY,how="left").sort_values(["family","source","target","ligand","receptor"]),"focus.csv")
    # 辅助读出完整的 HLA-E/B2M 与 CD94/NKG2A。此项不伪装成数据库 LIANA 名次。
    aux=pd.DataFrame([(s,t,"HLA-E_B2M","KLRC1_KLRD1") for s in SEND for t in ["NK_T_mixed","NK_CD56dim","NK_cytotoxic"]],columns=KEY)
    nk=e.enrich(aux)
    for i,g in enumerate(GROUPS):
        for gene in ["HLA-E","B2M","KLRC1","KLRD1"]:
            nk[g+"_"+gene+"_prop"]=[e.complex(row.source if gene in ["HLA-E","B2M"] else row.target,gene)[1][i] for row in nk.itertuples()]
    save(nk,"nk_subtypes.csv")
    print("汇总",len(inter),"个互作方向，",len(f),"条预设方向，",len(nk),"条 NK 辅助读出",flush=True)
if __name__=="__main__":
    run()
