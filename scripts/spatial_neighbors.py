"""任务 11。阵列六邻接、共定位、空间距离和 B 谱系连通区域。"""
import json
import numpy as np
import pandas as pd
from PIL import Image
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, rankdata
from spatial_preflight import RAW, TAB, LOCAL
from spatial_validation import read_weights, save, write_json

FOCUS = ["Treg", "NK_T_mixed"]
EP = "Tumor_epi"


def graph(coords):
    # 只连接阵列内实际相邻且同时在组织内的点。保留组织孔洞，不跨孔补邻居。
    rc = list(map(tuple, coords[["array_row","array_col"]].values))
    lookup = {pair:i for i,pair in enumerate(rc)}
    assert len(lookup) == len(coords)
    edges = [(i, lookup[(r+dr,c+dc)]) for i,(r,c) in enumerate(rc)
             for dr,dc in ((0,2),(1,1),(1,-1)) if (r+dr,c+dc) in lookup]
    i,j = np.array(edges).T
    mat = sparse.csr_matrix((np.ones(len(edges)), (i,j)), shape=(len(rc),len(rc)))
    mat = mat + mat.T
    deg = np.asarray(mat.sum(axis=1)).ravel()
    assert deg.max() == 6 and mat.diagonal().sum() == 0
    # 阵列平面以相邻 spot 中心间距为一单位。
    plane = coords[["array_col","array_row"]].values * [0.5,np.sqrt(3)/2]
    np.testing.assert_allclose(np.linalg.norm(plane[i]-plane[j],axis=1),1)
    xy = coords[["pxl_col_in_fullres","pxl_row_in_fullres"]].values
    pixel_dist = np.linalg.norm(xy[i]-xy[j],axis=1)
    assert pixel_dist.max()/pixel_dist.min() < 1.05
    print("组织边数", len(edges), "邻居数范围", deg.min(), deg.max(), "中心间距像素", np.quantile(pixel_dist,[0,.5,1]))
    return mat, plane


def neighbors(mat, w):
    deg = np.asarray(mat.sum(axis=1)).ravel()
    out = (mat @ w.values) / np.maximum(deg[:,None],1)
    out[deg==0] = np.nan
    return pd.DataFrame(out,index=w.index,columns=w.columns)


def analyze_pairs(stage, mode, w, mat, plane, threshold=.10):
    # 同点与邻点分别报告。邻点方向从行对应的中心点指向列对应的邻点均值。
    nearby = neighbors(mat,w)
    valid = nearby[EP].notna()
    same = w.corr(method="spearman")
    neigh = pd.DataFrame({k:w.loc[valid].corrwith(nearby.loc[valid,k],method="spearman") for k in w},
                         index=w.columns)
    assert np.isfinite(neigh.values).all() and np.allclose(np.diag(same),1)
    if stage=="full" and mode in ("weights","clr") and threshold==.10:
        save(same.rename_axis("focal"), f"colocation_{mode}_same.csv", True)
        save(neigh.rename_axis("focal"), f"colocation_{mode}_neighbor.csv", True)
    target = w[EP] >= w[EP].quantile(1-threshold)
    dist = cKDTree(plane[target]).query(plane)[0]
    rows=[]
    for k in FOCUS:
        high = w[k] >= w[k].quantile(1-threshold)
        rows.append(dict(stage=stage,mode=mode,top_fraction=threshold,focal=k,spots=len(w),
            with_neighbors=int(valid.sum()),same=same.loc[k,EP],neighbor=neigh.loc[k,EP],
            reverse_neighbor=neigh.loc[EP,k],high_n=int(high.sum()),epithelial_high_n=int(target.sum()),
            overlap=int((high & target).sum()), within_one=int((high & (dist<=1+1e-8)).sum()),
            median_distance=float(np.median(dist[high])),all_median_distance=float(np.median(dist))))
    return rows


def image_data(coords):
    folder=RAW/"spatial"
    scale=json.loads((folder/"scalefactors_json.json").read_text())
    xy=coords[["pxl_col_in_fullres","pxl_row_in_fullres"]].values*scale["tissue_hires_scalef"]
    radius=scale["spot_diameter_fullres"]*scale["tissue_hires_scalef"]/2
    im=Image.open(folder/"tissue_hires_image.png").convert("RGB")
    assert ((xy>radius)&(xy+radius<np.array(im.size))).all()
    return im,xy,radius


def depth_sensitivity(stage,w,mat,depth):
    # 事后敏感性分析。对秩做线性残差化，同点控制中心深度，邻点再控制邻域平均深度。
    frame=w.copy()
    frame["depth"]=depth.astype(float)
    nearby=neighbors(mat,frame)
    rows=[]
    for name,target in [("same",frame),("neighbor",nearby)]:
        valid=target.depth.notna()
        cov=[np.ones(valid.sum()),rankdata(frame.depth[valid])]
        if name=="neighbor":
            cov.append(rankdata(nearby.depth[valid]))
        design=np.column_stack(cov)
        for k in FOCUS:
            y=rankdata(np.column_stack([frame[k][valid],target[EP][valid]]),axis=0)
            residual=y-design@np.linalg.lstsq(design,y,rcond=None)[0]
            rows.append(dict(stage=stage,scale=name,focal=k,n=int(valid.sum()),
                spearman=np.corrcoef(y.T)[0,1],partial_spearman=np.corrcoef(residual.T)[0,1]))
    return rows


def image_review(coords, w, markers):
    im,xy,radius=image_data(coords)
    # H&E 灰度是图像特征，不能替代细胞密度、病理分区或病理医师判读。
    gray=np.array(im.convert("L"))
    yy,xx=np.mgrid[-8:9,-8:9]
    disk=(xx**2+yy**2)<=radius**2
    ix,iy=np.rint(xy).astype(int).T
    shade=gray[iy[:,None]+yy[disk],ix[:,None]+xx[disk]].mean(1)
    rows=[]
    for k in w:
        high=w[k]>=w[k].quantile(.9)
        rows.append(dict(kind=k,n_high=int(high.sum()),median_gray_high=np.median(shade[high]),
            median_gray_rest=np.median(shade[~high]),gray_spearman=spearmanr(shade,w[k]).statistic,
            median_training_umi_high=np.median(markers.training_umi[high]),
            median_training_umi_rest=np.median(markers.training_umi[~high])))
    save(pd.DataFrame(rows),"he_comparison.csv")


def clusters(mat, high):
    block=mat[high][:,high]
    count, labels = connected_components(block,directed=False)
    sizes=np.bincount(labels)
    assert len(sizes)==count and sizes.sum()==high.sum()
    order=np.argsort(-sizes,kind="stable")
    ids=np.zeros(mat.shape[0],dtype=int)
    ids[high]=np.argsort(order)[labels]+1
    return ids,sizes[order],block.nnz//2


def b_regions(stage,w,mat,coords,markers):
    # 前 10% 为主描述，5% 和 15% 核对阈值依赖。随机散布仅作参考，不是空间显著性检验。
    scores=w.B_lineage.to_numpy()
    out=[]
    for frac in (.05,.10,.15):
        cutoff=np.quantile(scores,1-frac)
        high=scores>=cutoff
        ids,sizes,edges=clusters(mat,high)
        h=int(high.sum())
        exp=(mat.nnz//2)*h*(h-1)/(len(w)*(len(w)-1))
        out.append(dict(stage=stage,top_fraction=frac,threshold=cutoff,high_n=h,components=len(sizes),
                        singletons=int((sizes==1).sum()),largest=int(sizes[0]),edges=edges,
                        expected_edges_uniform=exp,edge_ratio=edges/exp))
        if frac!=.10:
            continue
        membership=coords[["array_row","array_col"]].copy()
        membership["region_id"]=ids
        save(membership[high],f"b_membership_{stage}.csv",True)
        # 独立验证模型未见 MS4A1/CD79A。全量模型中这两基因已参与训练。
        tab=[]
        for rid in range(1,len(sizes)+1):
            mask=ids==rid
            region=coords.loc[mask]
            row=dict(region_id=rid,n=int(mask.sum()),median_weight=np.median(scores[mask]),
                     row_min=region.array_row.min(),row_max=region.array_row.max(),
                     col_min=region.array_col.min(),col_max=region.array_col.max(),
                     median_training_umi=np.median(markers.training_umi[mask]))
            for gene in ("MS4A1","CD79A"):
                obs=markers[gene+"_obs"]>0
                row[gene+"_positive"]=int(obs[mask].sum())
                row[gene+"_fraction"]=float(obs[mask].mean())
                row[gene+"_rest_fraction"]=float(obs[~mask].mean())
            tab.append(row)
        df=pd.DataFrame(tab)
        save(df,f"b_regions_{stage}.csv")
        print(stage,"B 谱系前三个连通区域",df.head(3).round(4).to_string(index=False))
    return out


def main():
    coords=pd.read_csv(TAB/"11_coordinates.csv",index_col=0)
    marks=pd.read_csv(LOCAL/"marker_maps.csv.gz",index_col=0)
    mat,plane=graph(coords)
    deg=np.asarray(mat.sum(axis=1)).ravel()
    assert coords.index.equals(marks.index)
    rows,regions,partial=[],[],[]
    for stage in ("full","validation"):
        w=read_weights(stage)
        assert coords.index.equals(w.index)
        for frac in (.05,.10,.15):
            rows.extend(analyze_pairs(stage,"weights",w,mat,plane,frac))
        logw=np.log(w)
        clr=logw.sub(logw.mean(axis=1),axis=0)
        rows.extend(analyze_pairs(stage,"clr",clr,mat,plane))
        mask=marks.training_umi.values>=1000
        rows.extend(analyze_pairs(stage,"train_umi_ge1000",w.loc[mask],mat[mask][:,mask],plane[mask]))
        regions.extend(b_regions(stage,w,mat,coords,marks))
        partial.extend(depth_sensitivity(stage,w,mat,marks.training_umi))
        if stage=="full":
            image_review(coords,w,marks)
    res=pd.DataFrame(rows)
    save(res,"focus_proximity.csv")
    save(pd.DataFrame(regions),"b_summary.csv")
    save(pd.DataFrame(partial),"depth_sensitivity.csv")
    print("控制训练基因深度的敏感性",pd.DataFrame(partial).round(4).to_string(index=False))
    sets=[]
    for stage in ("full","validation"):
        table=pd.read_csv(TAB/f"11_b_membership_{stage}.csv",index_col=0)
        sets.append(set(table.index[table.region_id==1]))
    print("B 最大区域共享点、并集及 Jaccard",len(sets[0]&sets[1]),len(sets[0]|sets[1]),
          len(sets[0]&sets[1])/len(sets[0]|sets[1]))
    # 直接检查留出实测信号，不以相关性替代亚型判定或通讯实验。
    obs=marks.filter(regex="_obs$").rename(columns=lambda col:col[:-4])
    nn=neighbors(mat,obs)
    measured=[]
    for gene in ("FOXP3","IL2RA","GNLY","KLRD1","MS4A1","CD79A"):
        for epithelial in ("EPCAM","KRT19"):
            measured.append(dict(gene=gene,epithelial=epithelial,
                same=obs[gene].corr(obs[epithelial],method="spearman"),
                neighbor=obs[gene].corr(nn[epithelial],method="spearman")))
    save(pd.DataFrame(measured),"measured_proximity.csv")
    write_json(dict(nodes=len(coords),edges=mat.nnz//2,isolated=int((deg==0).sum()),
                    components=int(connected_components(mat,directed=False,return_labels=False)),
                    degree_counts={str(i):int((deg==i).sum()) for i in range(7)},
                    train_umi_ge1000=int(mask.sum())), "neighbors")
    print(res[res.top_fraction==.1].round(4).to_string(index=False))
    print(pd.DataFrame(regions).round(4).to_string(index=False))
    print(pd.DataFrame(measured).round(4).to_string(index=False))
    print("邻接与共定位核对通过。")


if __name__ == "__main__":
    main()
