"""任务 11。用共同的图像方向展示相对映射、验证和空间格局。"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageOps
from spatial_preflight import TAB, FIG, LOCAL
from spatial_neighbors import image_data
from spatial_validation import CLASSES, read_weights

INK, MUTED, TEAL, WARM, BLUE = "#153344","#486375","#00776f","#b74a28","#325a99"
LABEL = dict(zip(CLASSES, ["CD4 T","CD8 T","NK/细胞毒 T 混合","Treg","B 谱系","巨噬细胞",
    "炎症单核","树突状细胞","肥大细胞","肿瘤上皮*","AT2","AT1","气道上皮","间质","内皮","增殖状态"]))
SHORT = ["CD4 T","CD8 T","NK/T 混合","Treg","B 谱系","巨噬","炎症单核","树突","肥大","肿瘤上皮*","AT2",
         "AT1","气道上皮","间质","内皮","增殖"]
CREDIT = "H&E 来自 10x Genomics · Human Lung Cancer (FFPE) · CC BY 4.0 · 已裁剪并叠加分析结果"
SEQ = LinearSegmentedColormap.from_list("spatial",["#edf4ee","#8dcdc1","#298f91","#18547b","#2c1b55"])
DIV = LinearSegmentedColormap.from_list("signed",["#13547d","#74adc8","#fcfaf4","#ecac7e","#9e311f"])


def setup():
    for path in ["/mnt/c/Windows/Fonts/msyh.ttc","C:/Windows/Fonts/msyh.ttc",
                 "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"]:
        if Path(path).exists():
            fm.fontManager.addfont(path)
            bold=Path(path).with_name("msyhbd.ttc")
            if bold.is_file():
                fm.fontManager.addfont(str(bold))
            mpl.rcParams["font.family"]=fm.FontProperties(fname=path).get_name()
            break
    else:
        raise RuntimeError("绘图需要中文字体，请安装 Noto Sans CJK 或提供微软雅黑")
    mpl.rcParams.update({"axes.unicode_minus":False, "text.color":INK, "axes.labelcolor":INK,
        "axes.edgecolor":"#d6e3e6", "xtick.color":MUTED,"ytick.color":MUTED,
        "axes.spines.right":False,"axes.spines.top":False,"figure.facecolor":"white",
        "axes.titlelocation":"left","axes.titleweight":"bold","font.size":10})


def table(name,index=None):
    return pd.read_csv(TAB/f"11_{name}",index_col=index)


def frame(width,height,title,subtitle):
    fig=plt.figure(figsize=(width,height),dpi=110)
    fig.text(.043,1-.33/height,title,size=19,weight="bold",va="center")
    fig.text(.043,1-.73/height,subtitle,size=11,color=MUTED,va="center")
    return fig


def finish(fig,name,note):
    fig.text(.043,.22/fig.get_figheight(),note,size=9,color=MUTED,va="center")
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    for a in fig.axes:
        if a.get_visible():
            box=a.get_tightbbox(renderer)
            assert box.x0>=-2 and box.y0>=-2 and box.x1<=fig.bbox.x1+2 and box.y1<=fig.bbox.y1+2, (name,box)
            assert box.y1 < fig.texts[1].get_window_extent(renderer).y0, (name,"图面与副标题相交")
    for text in fig.texts:
        box=text.get_window_extent(renderer)
        assert box.x0>=0 and box.x1<=fig.bbox.x1 and box.y0>=0 and box.y1<=fig.bbox.y1
    dest=FIG/f"11_{name}.png"
    fig.savefig(dest,dpi=170,facecolor="white")
    plt.close(fig)
    with Image.open(dest) as pic:
        assert np.asarray(pic.convert("L")).std()>8
        print(name,pic.size,"图像边界与像素检查通过",flush=True)


def convergence():
    fig=frame(12,5.4,"两次独立训练的目标函数变化","Tangram clusters  /  Adam  /  学习率 0.1  /  随机种子 11  /  每次 1,000 轮")
    ax,bx=fig.subplots(1,2,gridspec_kw=dict(left=.09,right=.97,top=.74,bottom=.24,wspace=.30))
    for name,color,label,ls in [("full",TEAL,"全量  11,570 个基因","-"),("validation",WARM,"验证  9,809 个基因","--")]:
        h=table(f"tangram_{name}_history.csv")
        ax.plot(h.epoch,h.loss,color=color,lw=2,label=label,ls=ls)
        end=h.tail(201)
        bx.plot(end.epoch,1e6*(end.loss-h.loss.iloc[-1]),color=color,lw=1.8,ls=ls)
    ax.set_title("全程损失")
    bx.set_title("末 200 轮相对第 1,000 轮的损失差 × 10⁶")
    ax.legend(frameon=False,loc="upper right")
    for a in [ax,bx]:
        a.set_xlabel("训练轮次")
        a.grid(axis="y",alpha=.2)
    finish(fig,"convergence","损失为密度 KL 散度减逐基因平均余弦相似度。每轮记录在该轮参数更新之前，较小的末段变化不能保证全局最优。")


def validation():
    vals=table("heldout_genes.csv.gz",0)
    r=vals.query("role == 'random'")
    markers=vals.query("role == 'marker'").sort_values("per10k_spearman")
    fig=frame(13.6,8.8,"留出基因的空间预测有多可靠","1,731 个随机基因用于总体评估，另看 30 个预留标记。每个点或每次相关均跨 3,858 个 spot 计算。")
    ax=fig.add_axes([.095,.59,.37,.24])
    bx=fig.add_axes([.095,.16,.37,.30])
    cx=fig.add_axes([.595,.12,.37,.71])
    for key,label,col in [("raw","原始计数",BLUE),("depth_only","仅深度",WARM),("per10k","按深度归一化",TEAL)]:
        x=np.sort(r[key+"_spearman"].values)
        ax.plot(x,np.arange(1,len(x)+1)/len(x),lw=2,color=col,label=f"{label}   {np.median(x):.3f}")
    ax.set_title("随机基因累计分布与中位数",pad=10)
    ax.legend(frameon=False,fontsize=9,loc="upper left")
    ax.set(xlabel="Spearman ρ",ylabel="累计比例",xlim=(-.5,1),ylim=(0,1.02))
    bx.scatter(r.detected_spots/3858,r.per10k_spearman,s=7,c=TEAL,alpha=.29,edgecolors="none")
    bx.axhline(0,c=MUTED,lw=.9)
    bx.set_title("检出率与归一化后的预测相关",pad=10)
    bx.set(xlabel="实测检出比例",ylabel="Spearman ρ",xlim=(0,1))
    for a in (ax,bx):
        a.grid(axis="y",alpha=.13)
    cx.axvline(0,c=INK,lw=.9)
    cx.set_title("预留标记的预测相关",pad=12)
    for i,(gene,row) in enumerate(markers.iterrows()):
        if i%2==0:
            cx.axhspan(i-.5,i+.5,color="#f0f5f6",zorder=-3)
        cx.plot([row.raw_spearman,row.per10k_spearman],[i,i],lw=1,c="#9eaeb7")
    for key,c,label,marker in [("raw",BLUE,"原始计数","o"),("per10k",TEAL,"按深度归一化","D")]:
        cx.scatter(markers[key+"_spearman"],np.arange(len(markers)),color=c,s=23,marker=marker,label=label,zorder=3)
    cx.set_yticks(np.arange(len(markers)),markers.index,fontsize=8.5)
    for label in cx.get_yticklabels():
        if label.get_text() in ["FOXP3","EPCAM","MARCO"]:
            label.set_color(WARM)
            label.set_weight("bold")
    cx.set(xlim=(-.21,1.04),ylim=(-.5,len(markers)-.5),xlabel="Spearman ρ")
    cx.legend(frameon=False,loc="lower right",fontsize=9)
    finish(fig,"heldout_validation","归一化使用各自训练基因总量。仅深度基线比较实测训练 UMI 与留出基因计数。标记表达的可预测性不能直接验证细胞身份。")


def heatmap():
    fig=frame(17.6,9.8,"16 类相对映射权重的空间相关","左图比较同一 spot。右图按行读取，比较中心点权重与列所示类别在相邻组织点的平均权重，排除中心点。")
    for left,suffix,title in [(.09,"same","同点 Spearman ρ"),(.578,"neighbor","六邻域 Spearman ρ")]:
        a=fig.add_axes([left,.18,.377,.677])
        mat=table("colocation_weights_"+suffix+".csv",0)
        assert list(mat)==list(mat.index)==CLASSES
        im=a.imshow(mat,cmap=DIV,vmin=-1,vmax=1)
        a.set_title(title,pad=9)
        a.set_xticks(range(16),SHORT,rotation=58,ha="right",fontsize=9)
        a.set_yticks(range(16),SHORT,fontsize=9)
        a.tick_params(length=0)
        for (i,j),val in np.ndenumerate(mat.values):
            a.text(j,i,f"{val:.2f}",ha="center",va="center",fontsize=7.5,color="white" if abs(val)>.63 else INK)
            if i in (2,3) and j==9:
                a.add_patch(Rectangle((j-.47,i-.47),.94,.94,fill=False,ec="#28114d",lw=1.6))
    cb=fig.add_axes([.69,.073,.28,.013])
    fig.colorbar(im,cax=cb,orientation="horizontal",ticks=[-1,-.5,0,.5,1])
    finish(fig,"colocation","方框标出 NK/细胞毒 T 混合群、Treg 与肿瘤上皮* 的比较。*沿用肺腺癌参考标签。单切片描述，不作独立样本显著性推断。")


class Tissue:
    def __init__(self):
        self.w=read_weights("full")
        self.coords=table("coordinates.csv",0)
        self.im,self.xy,self.radius=image_data(self.coords)
        self.pale=ImageOps.grayscale(self.im)
        self.limits=(175,1535,1555,80)
        assert self.w.index.equals(self.coords.index)

    def panel(self,a,title,values=None,plain=False,limits=None):
        a.imshow(self.im if plain else self.pale,cmap="gray",vmin=0,vmax=255,
                 alpha=1 if plain else .48,interpolation="bilinear")
        left,right,bottom,top=limits or self.limits
        a.set_xlim(left,right)
        a.set_ylim(bottom,top)
        a.axis("off")
        a.set_title(title,pad=5,fontsize=11)
        if values is not None:
            cap=float(np.quantile(values,.99))
            assert cap>0
            s=(a.get_position().width*a.figure.get_figwidth()*72*2*self.radius/(right-left))**2
            a.scatter(*self.xy.T,s=s,c=values,cmap=SEQ,vmin=0,vmax=cap,lw=0,alpha=.93)
        return a

    def maps(self):
        fig=frame(14,16.9,"16 类相对映射权重与组织位置","全量模型  /  每幅图按该类第 99 百分位封顶，右侧数值为色标上限。深色表示该类相对权重高，跨类别比较请读取权重表。")
        grid=fig.subplots(4,4,gridspec_kw=dict(left=.039,right=.967,bottom=.065,top=.919,wspace=.08,hspace=.16))
        for k,a in zip(CLASSES,grid.ravel()):
            self.panel(a,LABEL[k],self.w[k])
            a.text(1,1.021,f"{self.w[k].quantile(.99):.1%}",color=TEAL,fontsize=10,ha="right",transform=a.transAxes)
        legend=fig.add_axes([.05,.039,.26,.009])
        legend.imshow(np.linspace(0,1,256)[None,:],aspect="auto",cmap=SEQ)
        legend.axis("off")
        fig.text(.325,.039,"从 0 至各自上限    ·    *肿瘤上皮沿用参考标签，未划定病理边界。",size=10)
        finish(fig,"weights_he",CREDIT)

    def inspect(self):
        fig=frame(14,8.8,"H&E 与留出标记的空间对照","左列为组织图像和训练基因深度。其余各列上排为验证模型权重，下排为同一位置的留出实测表达。各面板按第 99 百分位封顶。")
        grid=fig.subplots(2,4,gridspec_kw=dict(left=.04,right=.97,top=.83,bottom=.1,wspace=.09,hspace=.18))
        val=read_weights("validation")
        obs=pd.read_csv(LOCAL/"marker_maps.csv.gz",index_col=0)
        assert obs.index.equals(val.index)
        self.panel(grid[0,0],"原始 H&E",plain=True)
        self.panel(grid[1,0],"训练基因总 UMI",obs.training_umi)
        for j,(kind,gene) in enumerate([("Tumor_epi","EPCAM"),("AT2","SFTPC"),("Macrophage","MARCO")],1):
            self.panel(grid[0,j],LABEL[kind]+"  ·  验证权重",val[kind])
            self.panel(grid[1,j],gene+"  ·  每万训练 UMI",obs[gene+"_obs"])
        finish(fig,"he_validation",CREDIT)

    def focus(self):
        fig=frame(14,9.4,"肿瘤上皮邻域与 B 谱系聚集区","上排为全量模型的分类权重，各类独立缩放至第 99 百分位。下排使用未见 CD79A 与 MS4A1 的验证模型，避免用训练标记自证。")
        grid=fig.subplots(2,4,gridspec_kw=dict(left=.04,right=.97,top=.82,bottom=.135,wspace=.09,hspace=.22))
        for a,k in zip(grid[0],["Tumor_epi","Treg","NK_T_mixed","B_lineage"]):
            self.panel(a,LABEL[k],self.w[k])
        ids=table("b_membership_validation.csv",0).region_id.reindex(self.coords.index,fill_value=0)
        main=ids==1
        obs=pd.read_csv(LOCAL/"marker_maps.csv.gz",index_col=0)
        bounds=np.array([self.xy[main].min(0),self.xy[main].max(0)])
        center=bounds.mean(0)
        side=np.ptp(bounds,axis=0).max()/2+64
        limits=(center[0]-side,center[0]+side,center[1]+side,center[1]-side)
        self.panel(grid[1,0],"B 谱系前 10% 与最大区域")
        grid[1,0].scatter(*self.xy[ids>1].T,color=BLUE,s=6,lw=0)
        grid[1,0].scatter(*self.xy[main].T,color=WARM,s=7,lw=0)
        grid[1,0].add_patch(Rectangle((limits[0],limits[3]),side*2,side*2,ec=INK,fill=False,lw=1.4))
        self.panel(grid[1,1],"方框内 H&E",plain=True,limits=limits)
        for a,gene in zip(grid[1,2:],["CD79A","MS4A1"]):
            positive=obs[gene+"_obs"].values>0
            self.panel(a,f"{gene}  ·  区内检出 {sum(main & positive)}/{sum(main)}",limits=limits)
            a.scatter(*self.xy[main].T,s=20,fc="none",ec=WARM,lw=.8)
            a.scatter(*self.xy[positive].T,s=8,lw=0,color=TEAL)
        fig.text(.044,.081,"左下橙点为最大连通区域，蓝点为其余高权重点。右侧两图橙圈标出该区域，绿点表示检出相应标记。聚集不等于 TLS。",size=10)
        finish(fig,"focus_regions",CREDIT)


if __name__=="__main__":
    setup()
    convergence()
    validation()
    heatmap()
    tissue=Tissue()
    tissue.maps()
    tissue.inspect()
    tissue.focus()
