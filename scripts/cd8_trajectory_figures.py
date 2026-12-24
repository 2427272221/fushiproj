"""任务 9 图件。UMAP 共用坐标，等宽箱展示密度，等频箱展示标记均值。"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
from cd8_pseudotime import LOC,TAB,FIG,GENES

COL={3:"#27658a",4:"#c6882f",5:"#a23e61"}
GROUP={3:"簇 3  效应记忆样",4:"簇 4  细胞毒 T",5:"簇 5  Trm 样"}
def style():
    for path in ("/mnt/c/Windows/Fonts/msyh.ttc","C:/Windows/Fonts/msyh.ttc","/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"):
        if Path(path).exists():
            fm.fontManager.addfont(path)
            mpl.rcParams["font.family"]=fm.FontProperties(fname=path).get_name()
            break
    mpl.rcParams.update({"axes.spines.right":False,"axes.spines.top":False,"axes.unicode_minus":False,
                         "axes.titlesize":12,"axes.labelsize":10,"figure.facecolor":"white","savefig.facecolor":"white"})

def draw():
    style()
    o=pd.read_csv(LOC/"cells.csv.gz",index_col=0)
    roots=pd.read_csv(LOC/"main_roots.csv").set_index("root")
    s=json.loads((TAB/"09_trajectory_summary.json").read_text(encoding="utf8"))
    b=pd.read_csv(TAB/"09_equal_width_bins.csv")
    tr=pd.read_csv(TAB/"09_marker_trends.csv")
    v=o.dropna(subset=["dpt"]).copy()
    order=np.random.default_rng(0).permutation(len(o)); sh=o.iloc[order]
    fig,ax=plt.subplots(1,3,figsize=(14,4.8),layout="constrained")
    for i,key in enumerate(["dpt","cluster","dpt_opposite"]):
        a=ax[i]
        if key=="cluster":
            colors=sh.cluster.map(COL).fillna("#b9bdc1")
            a.scatter(sh.u1,sh.u2,c=colors,s=2,linewidths=0,rasterized=True)
            handles=[Line2D([],[],marker="o",linestyle="none",color=c,label=label) for c,label in
                     [(COL[k],GROUP[k]) for k in COL]+[("#b9bdc1","其他任务 8 簇")]]
            a.legend(handles=handles,fontsize=8,frameon=False,loc="upper left",ncol=2)
        else:
            im=a.scatter(sh.u1,sh.u2,c=sh[key],s=2,cmap="viridis",vmin=0,vmax=1,linewidths=0,plotnonfinite=True,rasterized=True)
            r=o.loc[roots.loc[key,"barcode"]]
            a.scatter(r.u1,r.u2,s=125,marker="*",color="#f46338",edgecolor="white",linewidth=.8)
            fig.colorbar(im,ax=a,shrink=.68,label="DPT")
        a.set(xticks=[],yticks=[],xlabel="UMAP 1",ylabel="UMAP 2",aspect="equal")
        a.set_title(["A   效应端定根","B   任务 8 亚簇","C   Trm 样端定根"][i],loc="left")
    fig.suptitle("CD8 候选细胞在同一邻居图上的拟时序与亚簇",fontsize=16)
    fig.savefig(FIG/"09_dpt_umap.png",dpi=165); plt.close(fig)

    fig,axes=plt.subplots(3,4,figsize=(14,8),sharex=True,layout="constrained")
    colors=["#286685"]*2+["#aa5847"]*3+["#856097"]*4+["#467c64"]*2
    group=["效应"]*2+["驻留"]*3+["耗竭相关"]*4+["干性／记忆"]*2
    v["bin"]=pd.qcut(v.dpt,20,labels=False,duplicates="drop")
    eq=v.groupby(["bin","Sample"],observed=True)[GENES].mean().groupby(level=0).mean()
    tr2=tr[["quantile","dpt"]].merge(eq,left_on="quantile",right_index=True)
    tr2.to_csv(TAB/"09_marker_trends_sample_balanced.csv",index=False,float_format="%.12g")
    for j,(g,a) in enumerate(zip(GENES,axes.flat)):
        a.plot(tr.dpt,tr[g],".-",color=colors[j],lw=1.8,ms=4)
        a.plot(tr2.dpt,tr2[g],"--",color="#525963",lw=1.2)
        a.set_title(f"{g}   ·   {group[j]}",loc="left",color=colors[j])
        a.set(xlim=(-.01,1.01),ylim=(0,None))
        a.grid(axis="y",alpha=.17)
    axes.flat[-1].axis("off")
    axes.flat[-1].legend(handles=[Line2D([],[],color="#394455",marker=".",label="细胞等权"),
                                 Line2D([],[],color="#525963",ls="--",label="箱内样本等权")],
                         loc="center",frameon=False,title="每点约 5% 的细胞")
    fig.supxlabel("效应端定根的 DPT（点位为箱内中位数）")
    fig.supylabel("平均 log1p 标准化表达；纵轴按基因缩放")
    fig.suptitle("11 个标记沿拟时序的表达",fontsize=16)
    fig.savefig(FIG/"09_marker_trends.png",dpi=160); plt.close(fig)

    center=(b.bin+.5)/20
    fig,axes=plt.subplots(2,2,figsize=(11,7.5),layout="constrained")
    a=axes[0,0]
    colors=["#b9bdc1",COL[3],COL[4],COL[5]]
    mat=[b.n-b.c3-b.c4-b.c5,b.c3,b.c4,b.c5]
    base=np.zeros(len(b))
    for arr,c,label in zip(mat,colors,["其他","簇 3","簇 4","簇 5"]):
        a.bar(center,arr,width=.048,bottom=base,color=c,label=label); base+=arr
    a.set(xlabel="DPT（20 个等宽箱）",ylabel="细胞数",xlim=(0,1),title="A   各状态的实际细胞密度");a.legend(fontsize=8,ncol=2,frameon=False)
    a=axes[0,1]
    for c in (3,4,5):
        y=np.sort(v.loc[v.cluster==c,"dpt"])
        a.plot(y,np.arange(1,len(y)+1)/len(y),color=COL[c],label=GROUP[c])
    a.set(xlabel="DPT",ylabel="簇内累计比例",xlim=(0,1),title="B   三个目标亚簇的拟时序分布");a.legend(fontsize=8,frameon=False)
    a=axes[1,0]
    a.plot(center,b.surgical_tumor_fraction,"o-",ms=3,color="#ae5b42",label="手术样本中肿瘤侧比例")
    a.plot(center,b.all_tumor_fraction,"s--",ms=3,color="#435a74",label="全部细胞中肿瘤来源比例（含活检）")
    a.set(xlim=(0,1),ylim=(0,1.03),xlabel="DPT（等宽箱）",ylabel="箱内细胞比例",title="C   肿瘤来源沿轨迹的分布")
    a.legend(fontsize=8,frameon=False)
    a=axes[1,1]; pairs=pd.read_csv(LOC/"paired.csv")
    for row in pairs.itertuples():
        a.plot([0,1],[row.nLung,row.tLung],".-",ms=7,lw=1.2,alpha=.85,color="#4c7b79" if row.tLung>=row.nLung else "#b58b71")
    p=s["paired"]
    a.set(xlim=(-.3,1.3),ylim=(0,1),xticks=[0,1],xticklabels=["正常","肿瘤"],ylabel="每样本 DPT 中位数",
          title=f"D   10 对手术样本  ·  双侧 p={p['p']:.3g}")
    fig.suptitle("从细胞密度到患者内比较",fontsize=16)
    fig.savefig(FIG/"09_dpt_distributions.png",dpi=165); plt.close(fig)
    # 给非目标亚簇保留独立的完整分布，而非只在 UMAP 中合并着色。
    fig,a=plt.subplots(figsize=(9,5),layout="constrained")
    ids=sorted(v.cluster.unique())
    vals=[v.loc[v.cluster.eq(c),"dpt"] for c in ids]
    boxes=a.boxplot(vals,orientation="horizontal",tick_labels=[f"簇 {c}   (n={len(t):,})" for c,t in zip(ids,vals)],showfliers=False,patch_artist=True)
    for box,c in zip(boxes["boxes"],ids):box.set_facecolor(COL.get(c,"#c2c8cd"))
    a.set(xlim=(0,1),xlabel="效应端定根的 DPT",title="纳入并集的全部任务 8 亚簇   ·   中线为中位数")
    fig.savefig(FIG/"09_all_subclusters.png",dpi=150);plt.close(fig)

if __name__=="__main__":
    draw()
