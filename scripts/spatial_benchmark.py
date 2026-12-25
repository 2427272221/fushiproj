"""任务 11 短程性能测试。禁止将预检模型解释为去卷积结果。"""
from pathlib import Path
from importlib.metadata import version
import gc
import json
import resource
import time
import inspect
from math import ceil
from lightning.pytorch.callbacks import Callback
import numpy as np
import pandas as pd
import anndata as ad
import torch
import pyro
import scvi
import cell2location
from cell2location.models import RegressionModel, Cell2location

ROOT=Path(__file__).resolve().parents[1]
LOCAL=ROOT/"data/interim/11_local"
TAB=ROOT/"results/tables"
torch.set_num_threads(2)
scvi.settings.seed=11
scvi.settings.dl_num_workers=0
results={"seed":11,"versions":{p:version(p) for p in ["cell2location","scvi-tools","pyro-ppl","torch","anndata","numpy","pandas"]},
    "cuda_available":torch.cuda.is_available(),"threads":2,
    "purpose":"runtime and memory only; no convergence or biological interpretation",
    "api":{x:str(inspect.signature(y)) for x,y in {"reference_train":RegressionModel.train,
        "spatial_train":Cell2location.train,"reference_export":RegressionModel.export_posterior}.items()}}

def checkpoint():
    (TAB/"11_benchmark.json").write_text(json.dumps(results,ensure_ascii=False,indent=2)+"\n",encoding="utf8")

class EpochClock(Callback):
    """排除初始化和第一轮预热，保留逐轮时间及真实优化步数。"""
    def __init__(self):
        self.history=[]

    def on_train_epoch_start(self,trainer,pl_module):
        self.start=time.perf_counter()
        self.step=trainer.global_step

    def on_train_epoch_end(self,trainer,pl_module):
        row=dict(epoch=trainer.current_epoch+1,seconds=time.perf_counter()-self.start,
                 steps=int(trainer.global_step-self.step),
                 peak_rss_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2)
        self.history.append(row)
        print("轮次记录",row,flush=True)

def bench(name,model,epochs,batch_size):
    timer=EpochClock()
    t=time.monotonic()
    model.train(max_epochs=epochs,batch_size=batch_size,train_size=1,accelerator="cpu",
        enable_progress_bar=False,callbacks=[timer],enable_checkpointing=False)
    elapsed=time.monotonic()-t
    print("可用损失记录",list(model.history),flush=True)
    metric=next(k for k in ["elbo_train","train_loss_epoch","train_loss","loss_train"] if k in model.history)
    losses=np.asarray(model.history[metric],dtype=float).reshape(-1)
    assert np.isfinite(losses).all() and len(losses)==epochs
    assert len(timer.history)==epochs
    for item,loss in zip(timer.history,losses):
        item["loss"]=float(loss)
        assert item["steps"]==ceil(model.adata.n_obs/batch_size)
    times=np.array([r["seconds"] for r in timer.history[1:]])
    row=dict(shape=list(model.adata.shape),epochs=epochs,batch_size=batch_size,
        history=timer.history,metric=metric,steady_epoch_median_s=float(np.median(times)),
        steady_step_median_s=float(np.median(times)/timer.history[-1]["steps"]),
        elapsed_seconds=elapsed,seconds_per_epoch=elapsed/epochs,
        peak_rss_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2,
        first_loss=float(losses[0]),last_loss=float(losses[-1]),
        loss_finite=True,convergence_assessed=False)
    results[name]=row
    checkpoint()
    print(name,"每轮秒数中位数",row["steady_epoch_median_s"],"峰值 GiB",row["peak_rss_gib"],flush=True)
    return row

def main():
    checkpoint()
    a=ad.read_h5ad(LOCAL/"reference_benchmark.h5ad")
    assert a.shape==(3200,11570) and a.obs.kind.nunique()==16
    results["reference_samples"]=int(a.obs.Sample.nunique())
    RegressionModel.setup_anndata(a,batch_key="Sample",labels_key="kind")
    m=RegressionModel(a)
    bench("reference_subset",m,epochs=3,batch_size=256)
    # 低轮数回归签名只用于 API 冒烟测试，正式模型需完整参考并检查收敛。
    t=time.monotonic()
    a=m.export_posterior(a,use_quantiles=True,add_to_varm=["q50"],
        sample_kwargs={"batch_size":256,"accelerator":"cpu"})
    results["reference_export_seconds"]=time.monotonic()-t
    factor_names=list(a.uns["mod"]["factor_names"])
    key="q50_per_cluster_mu_fg"
    if key in a.varm:
        frame=a.varm[key]
        vals=frame.to_numpy() if hasattr(frame,"to_numpy") else frame
        signatures=pd.DataFrame(vals,index=a.var_names,columns=factor_names)
    else:
        raise RuntimeError(f"Posterior signature key missing: {list(a.varm.keys())}")
    assert np.isfinite(signatures.to_numpy()).all() and (signatures.to_numpy()>0).all()
    assert signatures.shape==(11570,16)
    checkpoint()
    del m,a
    pyro.clear_param_store()
    gc.collect()
    full=ad.read_h5ad(LOCAL/"spatial_benchmark.h5ad")
    assert full.shape==(3858,11570) and full.obs_names.is_unique
    # 随机抽取组织内 spot，短程训练从不使用全切片。
    picks=np.random.default_rng(11).choice(full.n_obs,512,replace=False)
    spatial=full[picks].copy()
    del full
    Cell2location.setup_anndata(spatial,batch_key="sample")
    m=Cell2location(spatial,cell_state_df=signatures.loc[spatial.var_names],
        N_cells_per_location=15,detection_alpha=20)
    # 15 仅用于计算成本测试，正式先验须结合 H&E 核计数确定。
    results["benchmark_only_prior"]={"N_cells_per_location":15,"detection_alpha":20}
    bench("spatial_subset",m,epochs=12,batch_size=128)
    # 仅外推相同的小批量计算成本，按实际优化步数取整，不声称等价于全批训练。
    ref=results["reference_subset"]["steady_step_median_s"]*ceil(96595/256)
    sp=results["spatial_subset"]["steady_step_median_s"]*ceil(3858/128)
    results["full_epoch_s"]={"reference":ref,"spatial":sp}
    results["estimated_runtime_hours"]={"reference_250":ref*250/3600,"spatial_30000":sp*30000/3600,
        "sum":(ref*250+sp*30000)/3600}
    results["runtime_estimate_caveat"]="按预热后每轮耗时中位数和每轮批次数外推。未计导出和收敛延长，整批训练用时与全量内存未实测。"
    checkpoint()
    print("全量小时数外推",results["estimated_runtime_hours"],flush=True)
    spatial=m.export_posterior(spatial,use_quantiles=True,add_to_obsm=["q50"],
        sample_kwargs={"batch_size":128,"accelerator":"cpu"})
    arr=np.asarray(spatial.obsm["q50_cell_abundance_w_sf"],dtype=float)
    assert arr.shape==(512,16) and np.isfinite(arr).all() and (arr>=0).all()
    totals=arr.sum(1,keepdims=True)
    assert np.all(totals>0)
    error=float(abs((arr/totals).sum(1)-1).max())
    assert error<1e-10
    results["subset_export"]={"shape":list(arr.shape),"nonnegative":True,"max_fraction_error":error,
        "process_peak_gib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2}
    print("仅检查试跑输出",results["subset_export"],flush=True)
    checkpoint()

if __name__=="__main__":
    main()
