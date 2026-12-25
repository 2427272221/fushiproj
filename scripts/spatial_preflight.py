"""任务 11 数据预检。保留原始计数，分块读取参考以控制内存。"""
from pathlib import Path
import hashlib
import json
import tarfile
import numpy as np
import pandas as pd
import anndata as ad
import h5py
from scipy import sparse
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/11_visium"
LOCAL = ROOT / "data/interim/11_local"
TAB = ROOT / "results/tables"
FIG = ROOT / "results/figures"
TYPES = {"CD4_T":[0], "CD8_T":[1], "NK_T_mixed":[3], "Treg":[9],
         "B_lineage":[7,15], "Macrophage":[2,4,16], "Inflam_mono":[8],
         "DC":[12,22], "Mast":[11], "Tumor_epi":[5], "AT2":[6], "AT1":[18],
         "Airway_epi":[17,20], "Stromal":[10,19], "Endothelial":[14,21], "Cycling":[13]}
MARKERS = {"Tumor_epi":["EPCAM","KRT8","KRT18","KRT19","KRT5","KRT14","TP63"],
    "AT2":["SFTPC","SFTPA1","SFTPA2","ABCA3"], "AT1":["AGER","CAV1","PDPN"],
    "Treg":["FOXP3","IL2RA","CTLA4","TIGIT"], "NK_T_mixed":["NKG7","GNLY","KLRD1","FCGR3A","CD3D","TRDC"],
    "CD8_T":["CD8A","CD8B","GZMK","GZMB"], "Macrophage":["LST1","TYROBP","C1QA","MARCO"],
    "Endothelial":["PECAM1","VWF","KDR"], "B_lineage":["MS4A1","CD79A"],
    "Stromal":["COL1A1","DCN","ACTA2"]}

def main():
    for path in [LOCAL,TAB,FIG]:
        path.mkdir(parents=True,exist_ok=True)
    with h5py.File(RAW / "filtered_feature_bc_matrix.h5") as h:
        g=h["matrix"]
        shape=tuple(int(x) for x in g["shape"][:])
        X=sparse.csc_matrix((g["data"][:],g["indices"][:],g["indptr"][:]),shape=shape).T.tocsr()
        names=pd.Index(g["features/name"].asstr()[:],name="gene_symbol")
        ids=g["features/id"].asstr()[:]
        feature_types=pd.Series(g["features/feature_type"].asstr()[:]).value_counts().to_dict()
        barcodes=pd.Index(g["barcodes"].asstr()[:])
    original_stats={"genes_detected":int((np.asarray(X.sum(axis=0)).ravel()>0).sum()),
        "median_umi":float(np.median(np.asarray(X.sum(axis=1)).ravel())),
        "median_genes":float(np.median(np.asarray((X>0).sum(axis=1)).ravel()))}
    print("Original feature metrics",original_stats,flush=True)
    assert original_stats["genes_detected"]==18066
    metrics=pd.read_csv(RAW/"metrics_summary.csv").iloc[0]
    assert metrics["Sample ID"]=="CytAssist_FFPE_Human_Lung_Squamous_Cell_Carcinoma"
    assert original_stats["median_genes"]==metrics["Median Genes per Spot"]==6174
    assert original_stats["median_umi"]==metrics["Median UMI Counts per Spot"]==13633
    assert X.shape==(metrics["Number of Spots Under Tissue"],metrics["Number of Genes"])
    # 官方摘要报告 13,991，本地 filtered 矩阵实算数值独立保留。
    # 不以预期值覆盖实际计数，差异须在报告中交代。
    duplicate_rows=pd.DataFrame({"gene":names,"ensembl":ids}).loc[names.duplicated(keep=False)]
    if len(duplicate_rows):
        print("Duplicate spatial feature symbols",duplicate_rows.to_dict("records"),flush=True)
        duplicate_rows.to_csv(TAB/"11_duplicate_symbols.csv",index=False)
        # 与仅有符号的参考相配时，对同符号的不同 Ensembl 行汇总原始计数。
        # 全部映射记录供审阅，不通过添加任意后缀丢弃计数。
        unique=pd.Index(names.unique(),name=names.name)
        mapping=sparse.csr_matrix((np.ones(len(names),dtype=np.int32),
            (np.arange(len(names)),unique.get_indexer(names))),shape=(len(names),len(unique)))
        X=(X@mapping).tocsr()
        names=unique
    assert names.is_unique and barcodes.is_unique and (X.data>=0).all()
    assert np.equal(X.data,np.floor(X.data)).all()
    positions=pd.read_csv(RAW/"spatial/tissue_positions.csv",index_col="barcode")
    inside=positions.in_tissue.eq(1)
    assert inside.sum()==X.shape[0]==3858
    assert set(positions.index[inside])==set(barcodes)
    spots=positions.loc[barcodes].copy()
    total=np.asarray(X.sum(axis=1)).ravel()
    genes=np.asarray((X>0).sum(axis=1)).ravel()
    gene_total=np.asarray(X.sum(axis=0)).ravel()
    gene_detect=np.asarray((X>0).sum(axis=0)).ravel()
    detected=gene_total>0
    # 官方摘要按 Ensembl feature 计数，符号合并可能减少非零基因数。
    assert np.median(total)==original_stats["median_umi"]
    scale=json.loads((RAW/"spatial/scalefactors_json.json").read_text())
    images={p.name:list(Image.open(p).size) for p in (RAW/"spatial").iterdir() if p.suffix in [".png",".jpg",".tiff"]}
    xy=spots[["pxl_col_in_fullres","pxl_row_in_fullres"]].to_numpy()
    hires=Image.open(RAW/"spatial/tissue_hires_image.png").convert("RGB")
    xyhi=xy*scale["tissue_hires_scalef"]
    assert ((xyhi>=0)&(xyhi<np.asarray(hires.size))).all()
    # 计数加权空间轮廓与官方组织掩膜叠图，用于人工检查配准。
    fig,axes=plt.subplots(1,3,figsize=(15,7))
    for ax in axes:
        ax.imshow(hires)
        ax.set_xlim(0,hires.width)
        ax.set_ylim(hires.height,0)
        ax.axis("off")
    axes[0].set_title("Official H&E image")
    allxy=positions[["pxl_col_in_fullres","pxl_row_in_fullres"]].to_numpy()*scale["tissue_hires_scalef"]
    axes[1].scatter(allxy[~inside,0],allxy[~inside,1],s=2,c="grey",alpha=.35)
    axes[1].scatter(xyhi[:,0],xyhi[:,1],s=3,c="#00c2d1",alpha=.45)
    axes[1].set_title(f"Tissue mask {inside.sum():,}/{len(positions):,} spots")
    dots=axes[2].scatter(xyhi[:,0],xyhi[:,1],c=np.log10(total+1),s=5,cmap="magma",alpha=.70)
    axes[2].set_title("log10(UMI + 1)")
    fig.colorbar(dots,ax=axes[2],fraction=.04,shrink=.6)
    fig.tight_layout()
    fig.savefig(FIG/"11_spatial_input_qc.png",dpi=180,bbox_inches="tight")
    plt.close(fig)
    with h5py.File(ROOT/"data/processed/adata_annotated.h5ad") as h:
        obs=ad.io.read_elem(h["obs"])
        var=ad.io.read_elem(h["var"])
        # 文件按 CSC 存储。重复按行从 HDF5 切片会扫描整列，改为一次读取再转 CSR。
        counts=ad.io.read_elem(h["layers/counts"])
        keep=obs.include_in_major_stats.astype(bool).to_numpy()
        kinds=obs.leiden.astype(int).map({i:k for k,cs in TYPES.items() for i in cs})
        assert keep.sum()==96595 and kinds[keep].notna().all() and kinds[~keep].isna().all()
        ref_names=var.index
        assert ref_names.is_unique and counts.shape==(96699,29634)
        shared=names[names.isin(ref_names)&detected]
        shared_all=names[names.isin(ref_names)]
        cols=ref_names.get_indexer(shared)
        shared_counts=counts[:,cols].tocsr()
        del counts
        print(f"Reference shared counts loaded {shared_counts.shape}, nnz={shared_counts.nnz}",flush=True)
        type_count=kinds[keep].value_counts().reindex(TYPES)
        type_count.rename_axis("kind").rename("cells").to_csv(TAB/"11_reference_coverage.csv")
        n_cells=np.zeros(len(shared),dtype=np.int64)
        totals=np.zeros(len(shared),dtype=np.int64)
        type_totals=np.zeros((len(shared),len(TYPES)),dtype=np.float64)
        sampling=np.random.default_rng(11)
        # 仅用于性能预检，每类至多 200 个细胞，保留各样本来源。
        take=[]
        for k in TYPES:
            ix=np.flatnonzero(keep&kinds.eq(k).to_numpy())
            take.extend(sampling.choice(ix,min(200,len(ix)),replace=False).tolist())
        take=np.asarray(sorted(take))
        preview=[]
        for start in range(0,len(obs),2048):
            stop=min(start+2048,len(obs))
            block=shared_counts[start:stop,:]
            sel=keep[start:stop]
            block_keep=block[sel]
            assert (block_keep.data>=0).all() and np.equal(block_keep.data,np.floor(block_keep.data)).all()
            n_cells+=np.asarray((block_keep>0).sum(axis=0)).ravel().astype(np.int64)
            totals+=np.asarray(block_keep.sum(axis=0)).ravel().astype(np.int64)
            for j,k in enumerate(TYPES):
                idx=kinds.iloc[start:stop].eq(k).to_numpy()&sel
                type_totals[:,j]+=np.asarray(block[idx].sum(axis=0)).ravel()
            ix=take[(take>=start)&(take<stop)]-start
            if len(ix): preview.append(block[ix])
            if start%20480==0:
                print(f"Reference checked through cell {stop}",flush=True)
        # cell2location 官方过滤器的同一逻辑，以完整参考计数计算。
        nonzero_mean=totals/np.maximum(n_cells,1)
        selected=(n_cells>5)&((nonzero_mean>1.12)|(n_cells>.03*int(keep.sum())))
        gene_stats=pd.DataFrame({"gene":shared,"reference_cells_detected":n_cells,"reference_umi":totals,
            "nonzero_mean":nonzero_mean,"passes_reference_filter":selected,
            "spatial_cells_detected":gene_detect[names.get_indexer(shared)],"spatial_umi":gene_total[names.get_indexer(shared)]})
        gene_stats.to_csv(TAB/"11_gene_intersection.csv.gz",index=False,compression={"method":"gzip","mtime":0})
        preview_obs=obs.iloc[take][["Sample"]].astype(str).copy()
        preview_obs["kind"]=pd.Categorical(kinds.iloc[take].to_numpy(),categories=list(TYPES))
        a=ad.AnnData(sparse.vstack(preview,format="csr"),obs=preview_obs,var=pd.DataFrame(index=shared))
        a[:,selected].copy().write_h5ad(LOCAL/"reference_benchmark.h5ad",compression="gzip")
    # 存储空间计数及均值签名，供空间模型的计算成本测试。
    # 均值签名不替代正式的负二项回归签名，性能预检不会输出生物学结论。
    selected_names=shared[selected]
    spatial=ad.AnnData(X[:,names.get_indexer(selected_names)],obs=spots.copy(),var=pd.DataFrame(index=selected_names))
    spatial.obs["sample"]="10x_LUSC_D1"
    spatial.obsm["spatial"]=xy
    spatial.write_h5ad(LOCAL/"spatial_benchmark.h5ad",compression="gzip")
    means=type_totals/np.asarray(type_count)[None,:]
    pd.DataFrame(means[selected],index=selected_names,columns=list(TYPES)).to_csv(LOCAL/"benchmark_mean_signatures.csv.gz")
    marker_rows=[]
    for kind,markers in MARKERS.items():
        for marker in markers:
            i=names.get_indexer([marker])[0]
            marker_rows.append(dict(kind=kind,gene=marker,in_spatial_features=i>=0,
                spatial_spots_detected=int(gene_detect[i]) if i>=0 else 0,
                spatial_umi=int(gene_total[i]) if i>=0 else 0,
                in_reference=marker in ref_names,in_model_gene_set=marker in selected_names))
    pd.DataFrame(marker_rows).to_csv(TAB/"11_marker_coverage.csv",index=False)
    run={"dataset":"Human Lung Cancer (FFPE), CytAssist, Squamous Cell Carcinoma, D1",
        "official_page":"https://www.10xgenomics.com/datasets/human-lung-cancer-ffpe-2-standard",
        "reference_shape":[96699,29634],"reference_included_cells":96595,"reference_types":16,
        "counts_nonnegative_integer":True,"spatial_shape":list(X.shape),"all_array_spots":len(positions),
        "tissue_spots":int(inside.sum()),"tissue_spot_fraction":float(inside.mean()),
        "detected_genes":int(detected.sum()),"feature_types":feature_types,
        "original_feature_metrics":original_stats,
        "official_summary_median_umi":13991,
        "metrics_csv_median_umi":float(metrics["Median UMI Counts per Spot"]),
        "matrix_minus_official_median_umi":original_stats["median_umi"]-13991,
        "official_original_feature_shape":[int(X.shape[0]),int(shape[0])],
        "duplicate_symbol_rows":len(duplicate_rows),
        "median_umi":float(np.median(total)),"median_genes":float(np.median(genes)),
        "umi_quantiles":dict(zip(["min","q05","q25","q50","q75","q95","max"],np.quantile(total,[0,.05,.25,.5,.75,.95,1]).tolist())),
        "genes_quantiles":dict(zip(["min","q05","q25","q50","q75","q95","max"],np.quantile(genes,[0,.05,.25,.5,.75,.95,1]).tolist())),
        "shared_all_features":len(shared_all),"shared_detected_genes":len(shared),
        "fraction_detected_spatial_genes_matched":float(len(shared)/detected.sum()),
        "fraction_spatial_umis_matched":float(X[:,names.get_indexer(shared)].sum()/X.sum()),
        "reference_filtered_shared_genes":int(selected.sum()),
        "reference_benchmark_shape":[len(take),int(selected.sum())],
        "images_wh":images,"scalefactors":scale,
        "hires_xy_min":xyhi.min(axis=0).tolist(),"hires_xy_max":xyhi.max(axis=0).tolist(),
        "coordinates_in_image_bounds":True,"visual_alignment_review":"人工复核见 notes/11_spatial_preflight.md",
        "files_sha256":{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [RAW/"filtered_feature_bc_matrix.h5",RAW/"spatial.tar.gz",RAW/"web_summary.html",RAW/"metrics_summary.csv"]}}
    (TAB/"11_preflight.json").write_text(json.dumps(run,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
    print(json.dumps(run,ensure_ascii=False,indent=2),flush=True)
if __name__=="__main__":
    main()
