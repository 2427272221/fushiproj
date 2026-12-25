"""任务 11。Tangram clusters 全量映射和独立留出验证，预检产生的原始计数汇总为输入。"""
import argparse
import gc
import json
import resource
import time
from importlib.metadata import version
from unittest.mock import patch

import anndata as ad
import numpy as np
import pandas as pd
import torch
import tangram as tg
from tangram import mapping_utils as mu
from scipy import sparse
from spatial_preflight import TAB, LOCAL, TYPES

SEED = 11
LR = 0.1
CLASSES = list(TYPES)
# 按类预留两个基因。独立随机组的总体相关性统计不混入这些指定标记。
PANEL = dict(CD4_T="IL7R LTB", CD8_T="CD8A GZMK", NK_T_mixed="GNLY KLRD1",
             Treg="FOXP3 IL2RA", B_lineage="MS4A1 CD79A", Macrophage="MARCO C1QA",
             Inflam_mono="S100A8 FCN1", DC="FCER1A CD1C", Mast="TPSAB1 CPA3",
             Tumor_epi="EPCAM KRT19", AT2="SFTPC ABCA3", AT1="AGER CAV1",
             Airway_epi="SCGB1A1 FOXJ1", Stromal="COL1A1 DCN",
             Endothelial="PECAM1 VWF", Cycling="MKI67 TOP2A")
MARKERS = {gene:k for k,pair in PANEL.items() for gene in pair.split()}
torch.set_num_threads(4)

def dump(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False)+"\n",encoding="utf8")

def write_csv(df, name, index=False):
    df.to_csv(TAB/("11_"+name), index=index, float_format="%.12g",
              compression={"method":"gzip","mtime":0} if name.endswith(".gz") else None)

def data():
    qc=json.loads((TAB/"11_preflight.json").read_text(encoding="utf8"))
    var=pd.read_csv(TAB/"11_gene_intersection.csv.gz")
    assert len(var)==qc["shared_detected_genes"]==16734 and var.gene.is_unique
    var=var.set_index("gene").query("passes_reference_filter")
    ref=pd.read_csv(LOCAL/"benchmark_mean_signatures.csv.gz",index_col=0)
    n=pd.read_csv(TAB/"11_reference_coverage.csv",index_col="kind").cells
    a=ad.read_h5ad(LOCAL/"spatial_benchmark.h5ad")
    assert a.shape==(3858,11570) and a.obs_names.is_unique and a.var_names.is_unique
    assert a.obs.in_tissue.eq(1).all() and n.sum()==96595
    assert list(n.index)==list(ref.columns)==CLASSES and len(CLASSES)==16
    assert ref.index.equals(var.index) and ref.index.equals(a.var_names)
    # 从预检中全部 96,595 个细胞的分组均值恢复每类基因原始计数之和，逐基因核对。
    sums=ref.mul(n,axis=1)
    np.testing.assert_allclose(sums,np.rint(sums),rtol=0,atol=1e-6)
    sums=sums.round().astype(np.int64)
    np.testing.assert_array_equal(sums.sum(axis=1),var.reference_umi)
    np.testing.assert_array_equal(np.asarray(a.X.sum(axis=0)).ravel(),var.spatial_umi)
    assert (sums.values>=0).all() and (a.X.data>=0).all()
    assert (sums.sum(axis=1)>0).all() and (var.spatial_umi>0).all()
    print("核对通过。96,595 个细胞，16 类，3,858 个 spot，11,570 个基因，计数闭合。")
    return a, sums, n

def split(genes):
    # 先按预设清单固定标记。再从其余基因中等概率无放回留出 15%。
    labels=pd.DataFrame(index=genes)
    labels["marker_for"]=[MARKERS.get(g,"") for g in genes]
    candidates=sorted(set(genes)-set(MARKERS))
    random_genes=np.random.default_rng(SEED).choice(candidates,round(.15*len(candidates)),replace=False)
    labels["role"]=np.where(labels.marker_for.ne(""),"marker",np.where(genes.isin(random_genes),"random","train"))
    assert {"FOXP3","EPCAM","MARCO","MS4A1","CD79A"}<=set(labels.query("role=='marker'").index)
    assert .10<=labels.role.ne("train").mean()<=.20
    print("验证划分",labels.role.value_counts().to_dict(),"未入建模集的预设标记",sorted(set(MARKERS)-set(genes)))
    return labels

def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2

def gram_loss(mapper):
    """仅适用于当前的两项损失。利用 16 类的低秩结构避免每轮构造稠密预测矩阵。"""
    m=mapper
    assert (m.lambda_g1,m.lambda_d,m.lambda_g2,m.lambda_r)==(1,1,0,0)
    assert m.target_density_enabled and m.source_density_enabled and m.S.shape[0]==16
    if not hasattr(m,"unit_G"):
        norm=torch.linalg.vector_norm(m.G,dim=0)
        assert norm.min()>0 and m.S.sum(0).min()>0
        m.unit_G=m.G/norm
    p=torch.softmax(m.M,dim=1)
    # 令 Y = PᵀS，逐基因点积为 sum_k S_kg (P G_unit)_kg。
    # ||Y_g||² = S_gᵀ(P Pᵀ)S_g。仅重排乘法顺序，不抽样或截断基因。
    dot=(m.S*(p@m.unit_G)).sum(0)
    length=((p@p.T@m.S)*m.S).sum(0).sqrt().clamp_min(1e-8)
    score=(dot/length).mean()
    kl=m._density_criterion(torch.log(m.d_source@p),m.d)
    return kl-score,score.item(),np.nan,kl.item(),np.nan

def check_loss(m,original,epoch):
    # 原版实算损失和对所有 logits 的梯度，与同一点的改写核对。
    native=original(m,verbose=False)[0]
    grad=torch.autograd.grad(native,m.M)[0]
    revised=gram_loss(m)[0]
    diff=torch.autograd.grad(revised,m.M)[0]-grad
    delta=abs((native-revised).item())
    rel=(torch.linalg.vector_norm(diff)/torch.linalg.vector_norm(grad)).item()
    check=dict(epoch=epoch,loss_delta=delta,max_grad_delta=diff.abs().max().item(),relative_grad_l2=rel)
    print("原版交叉核对",check)
    assert delta<2e-6 and check["max_grad_delta"]<2e-8 and rel<.001
    return check

def fit(stage,epochs):
    a,sums,n=data()
    parts=split(sums.index)
    if stage=="pilot":
        write_csv(parts.rename_axis("gene"),"gene_split.csv.gz",True)
    else:
        frozen=pd.read_csv(TAB/"11_gene_split.csv.gz",index_col=0,keep_default_na=False)
        pd.testing.assert_frame_equal(parts,frozen,check_names=False,check_dtype=False)
    genes=parts.index[parts.role=="train"].tolist() if stage=="validation" else parts.index.tolist()
    # 物理剔除留出列，密度先验、归一化及训练矩阵都只接触训练数据。
    coords=a.obs[["array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres"]].copy()
    spot_names=pd.Index([f"r{r:02d}_c{c:03d}" for r,c in coords[["array_row","array_col"]].values],name="spot_id")
    assert spot_names.is_unique
    coords.index=spot_names
    spatial=ad.AnnData(a[:,genes].X.toarray().astype(np.float32),obs=pd.DataFrame(index=spot_names),
                       var=pd.DataFrame(index=genes))
    del a
    prior=(n/n.sum()).astype(float)
    totals=sums.loc[genes,CLASSES].to_numpy().T.copy()
    sc=ad.AnnData(totals,obs=pd.DataFrame({"kind":CLASSES},index=CLASSES),var=pd.DataFrame(index=genes))
    tg.pp_adatas(sc,spatial,genes=genes,gene_to_lowercase=False)
    for obj in (sc,spatial):
        assert set(obj.uns["training_genes"])==set(genes)
        obj.uns["training_genes"]=genes
    # Tangram 1.0.4 对聚合后的密集矩阵也调用 toarray。只在本进程转为 CSR。
    # 每类已合并成一行，恢复原始细胞占比，避免每类误赋相同先验。
    aggregate=mu.adata_to_cluster_expression
    def from_totals(adata, cluster_label, scale=True, add_density=True):
        assert scale and add_density and adata.n_obs==16
        z=aggregate(adata,cluster_label,scale=True,add_density=True)
        order=z.obs[cluster_label].tolist()
        z.obs["cluster_density"]=prior.loc[order].to_numpy()
        np.testing.assert_array_equal(z.X,sums.loc[genes,order].values.T)
        z.X=sparse.csr_matrix(z.X)
        return z
    # 逐轮记录时钟。原版短测作为基线，另测等价计算后再正式训练。
    ticks,checks=[],[]
    # pandas 3 的字符串索引序列无法直接由本机 torch.tensor 读入，保持原顺序传 ndarray。
    mapper_init=mu.mo.Mapper.__init__
    def init_array(self,*args,**kwargs):
        d=np.asarray(kwargs["d"],dtype=np.float32)
        np.testing.assert_allclose(d,spatial.X.sum(1,dtype=float)/spatial.X.sum(dtype=float),rtol=2e-6)
        kwargs["d"]=d
        return mapper_init(self,*args,**kwargs)
    original=mu.mo.Mapper._loss_fn
    def timed(self,*args,**kwargs):
        if stage=="audit" and len(ticks) in (0,epochs-1):
            checks.append(check_loss(self,original,len(ticks)+1))
        ticks.append(time.perf_counter())
        if len(ticks)%100==0:
            print(stage,"轮次",len(ticks),"累计秒",round(ticks[-1]-ticks[0],1),"峰值 GiB",round(peak(),2))
        return original(self,*args,**kwargs) if stage=="pilot" else gram_loss(self)
    gc.collect()
    t0=time.perf_counter()
    with patch.object(mu,"adata_to_cluster_expression",from_totals), patch.object(mu.mo.Mapper,"_loss_fn",timed), patch.object(mu.mo.Mapper,"__init__",init_array):
        result=tg.map_cells_to_space(sc,spatial,mode="clusters",cluster_label="kind",scale=True,
                    density_prior="rna_count_based",lambda_d=1,lambda_g1=1,
                    lambda_g2=0,lambda_r=0,learning_rate=LR,random_state=SEED,
                    device="cpu",num_epochs=epochs,verbose=False)
    elapsed=time.perf_counter()-t0
    assert len(ticks)==epochs and result.var_names.equals(spot_names)
    assert set(result.uns["train_genes_df"].index)==set(genes)
    history=result.uns["training_history"]
    traj=pd.DataFrame({"epoch":np.arange(1,epochs+1),"cosine":np.array(history["main_loss"],float),
                       "density_kl":np.array(history["kl_reg"],float),"seconds":np.r_[np.diff(ticks),np.nan]})
    # 禁用的正则项在 1.0.4 日志中为 NaN，总损失按实际启用的两项精确重建。
    traj["loss"]=traj.density_kl-traj.cosine
    assert np.isfinite(traj[["cosine","density_kl","loss"]]).all().all()
    # M[k,s] 是 P(spot | type)。转置后乘相同来源先验，再逐 spot 归一化。
    matrix=pd.DataFrame(np.asarray(result.X,dtype=np.float64).T,index=spot_names,
                        columns=result.obs.kind.tolist())[CLASSES]
    assert matrix.shape==(3858,16) and (matrix.values>=0).all()
    np.testing.assert_allclose(matrix.sum(0),1,rtol=1e-5)
    mass=matrix.mul(prior,axis=1)
    weights=mass.div(mass.sum(axis=1),axis=0)
    error=float(abs(weights.sum(axis=1)-1).max())
    assert np.isfinite(weights.values).all() and weights.min().min()>=0 and error<1e-10
    dt=np.diff(ticks)[2:-1] if stage=="audit" else np.diff(ticks)[2:]
    info=dict(stage=stage,versions={p:version(p) for p in ["tangram-sc","scanpy","anndata","torch","scipy","numpy","pandas"]},
        genes=len(genes),spots=len(weights),classes=len(n),cells=int(n.sum()),threads=torch.get_num_threads(),
        mode="clusters",seed=SEED,epochs=epochs,learning_rate=LR,scale=True,density_prior="rna_count_based",
        lambda_d=1,lambda_g1=1,lambda_g2=0,lambda_r=0,elapsed_s=elapsed,peak_rss_gib=peak(),
        median_epoch_s=float(np.median(dt)),epoch_s_iqr=np.quantile(dt,[.25,.75]).tolist(),
        predicted_1000_epochs_minutes=float(np.median(dt)*1000/60),
        first_loss=traj.loss.iloc[0],last_loss=traj.loss.iloc[-1],
        first_cosine=traj.cosine.iloc[0],last_cosine=traj.cosine.iloc[-1],
        last_50_change=float(traj.loss.iloc[max(0,epochs-51)]-traj.loss.iloc[-1]),row_error=error)
    info["loss_implementation"]="native" if stage=="pilot" else "gram"
    if stage=="audit":
        hist=pd.read_csv(TAB/"11_tangram_pilot_history.csv")
        assert len(hist)==epochs
        info["checks"]=checks
        info["max_native_trajectory_delta"]=float(abs(hist.loss-traj.loss).max())
        assert info["max_native_trajectory_delta"]<2e-6
        assert 2*info["predicted_1000_epochs_minutes"]<120
    write_csv(traj,"tangram_"+stage+"_history.csv")
    if stage in ("full","validation"):
        write_csv(weights,"weights_"+stage+".csv.gz",True)
        write_csv(coords,"coordinates.csv",True)
        np.savez_compressed(LOCAL/(stage+"_mapping.npz"),M=matrix.to_numpy(),prior=prior.to_numpy(),
                            genes=np.array(genes),ids=np.asarray(spot_names,dtype=str))
    dump(TAB/("11_tangram_"+stage+".json"),info)
    print(json.dumps(info,ensure_ascii=False))

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("stage",choices=["pilot","audit","validation","full"])
    ap.add_argument("--epochs",type=int,required=True)
    args=ap.parse_args()
    assert args.epochs>=6
    fit(args.stage,args.epochs)
