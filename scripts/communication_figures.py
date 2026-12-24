"""任务 10 图。网络覆盖和同一样本内的表达效应分开显示。"""
import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
from communication_liana import GROUPS, TAB, FIG, TYPES, save

INK = "#193644"
MUTED = "#486170"
PAL = {"all":"#495970", "normal":"#117873", "tumor":"#be5335"}
LABEL = dict(zip(TYPES, ["CD4 T","CD8 T","NK/T 混合","Treg","B 谱系","巨噬","炎症单核","树突",
                         "肥大","肿瘤上皮*","AT2","AT1","气道上皮","间质","内皮","增殖状态"]))
def setup():
    for path in ["/mnt/c/Windows/Fonts/msyh.ttc","C:/Windows/Fonts/msyh.ttc",
                 "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"]:
        if Path(path).exists():
            fm.fontManager.addfont(path)
            mpl.rcParams["font.family"]=fm.FontProperties(fname=path).get_name()
            break
    mpl.rcParams.update({"axes.unicode_minus":False,"axes.labelcolor":INK,"text.color":INK,
                         "xtick.color":INK,"ytick.color":INK,"figure.facecolor":"white"})
    FIG.mkdir(exist_ok=True,parents=True)

def network():
    setup()
    out=[]
    names=list(TYPES)
    for group in GROUPS:
        d=pd.read_csv(TAB/f"10_network_{group}.csv.gz")
        mat=pd.crosstab(d.source,d.target).reindex(index=names,columns=names,fill_value=0)
        assert int(mat.to_numpy().sum())==len(d)
        out.append(mat)
    save(pd.concat([mat.stack().rename("n_interactions").reset_index().assign(group=group)
                    for group,mat in zip(GROUPS,out)]),"sender_receiver.csv")
    fig=plt.figure(figsize=(17.6,7.8))
    pos=[.069,.369,.669]
    mx=max(m.to_numpy().max() for m in out)
    cm=LinearSegmentedColormap.from_list("sea",["#f6faf9","#c9e7e1","#72beb5","#227e86","#103b5a"])
    order=[0,2,1]
    for col,(i,title) in enumerate(zip(order,["全样本   /   26 份","正常肺   /   11 份","肿瘤   /   15 份"])):
        a=fig.add_axes([pos[col],.214,.272,.614])
        m=out[i].to_numpy()
        im=a.imshow(m,cmap=cm,vmin=0,vmax=mx,aspect="auto",interpolation="nearest")
        a.set_title(f"{title}       {m.sum():,} 条",fontsize=12,loc="left",pad=12,color=PAL[GROUPS[i]])
        a.set_yticks(range(16),list(LABEL.values()) if not col else [""]*16,fontsize=9)
        a.set_xticks(range(16),list(LABEL.values()),rotation=55,ha="right",fontsize=8.6)
        for row in range(16):
            for j in range(16):
                a.text(j,row,str(m[row,j]),ha="center",va="center",fontsize=6.9,
                       color="white" if m[row,j]>.62*mx else INK)
        for spine in a.spines.values():spine.set_visible(False)
        a.tick_params(length=0,pad=4)
    fig.text(.013,.944,"潜在互作网络   /   发送与接收",fontsize=18,weight="bold")
    fig.text(.013,.901,"行表示发送细胞，列表示接收细胞。每格为通过检出门槛的配体–受体条目数，三图共用色标。",fontsize=11,color=MUTED)
    cb=fig.colorbar(im,cax=fig.add_axes([.956,.214,.008,.614]));cb.ax.tick_params(labelsize=8)
    fig.text(.015,.035,"* 肿瘤上皮为簇 5 工作注释。每个必需亚基需在对应细胞群中检出至少 10%。组内细胞数和样本数会影响检出范围，格中计数不能代表信号通量。",fontsize=10,color=MUTED)
    fig.savefig(FIG/"10_sender_receiver.png",dpi=175);plt.close(fig)

def focus():
    """预设方向的样本级配对表达效应；点色表示池化 LIANA 检出范围。"""
    setup()
    d=pd.read_csv(TAB/"10_focus.csv")
    assert len(d)==81 and d.family.nunique()==7
    d["coverage"]=np.select(
        [d.tumor_rank.notna() & d.normal_rank.notna(),d.tumor_rank.notna(),d.normal_rank.notna()],
        ["肿瘤与正常均检出","仅肿瘤池检出","仅正常池检出"],default="两组均未检出")
    d["label"]=(d.source.map(LABEL)+" → "+d.target.map(LABEL)+"   ·   "+d.ligand+"–"+d.receptor)
    order=["TGFB","CXCR3","CCR5","PD1","NKG2A","IL10","VEGF"]
    d["family_order"]=d.family.map({name:i for i,name in enumerate(order)})
    d=d.sort_values(["family_order","paired_delta"],ascending=[True,False],na_position="last").reset_index(drop=True)
    d["row"]=np.arange(len(d))
    colors={"肿瘤与正常均检出":"#216b66","仅肿瘤池检出":"#bd5538",
            "仅正常池检出":"#667a9a","两组均未检出":"#b9c3c8"}
    fig,ax=plt.subplots(figsize=(14.5,20.5))
    ax.axvline(0,color="#6f8187",lw=1,zorder=0)
    bounds=[]
    for name in order:
        q=d.loc[d.family.eq(name)]
        if q.empty:continue
        bounds.append((name,q.row.min(),q.row.max()))
        ax.text(-.255,(q.row.min()+q.row.max())/2,name,ha="right",va="center",weight="bold",fontsize=10,color=INK)
        ax.axhline(q.row.max()+.5,color="#dce4e4",lw=.8,zorder=0)
    for status,color in colors.items():
        q=d.loc[d.coverage.eq(status)&d.paired_delta.notna()]
        ax.scatter(q.paired_delta,q.row,s=28+3.3*q.n_pairs,c=color,label=status,
                   edgecolors="white",linewidths=.55,zorder=3)
    ax.set_yticks(d.row,d.label,fontsize=7.3)
    ax.invert_yaxis()
    ax.set_xlim(-.28,.7)
    ax.set_xlabel("患者配对表达分数差（肿瘤 − 正常）",fontsize=10)
    ax.set_title("预设配体–受体方向的配对表达效应",loc="left",fontsize=16,weight="bold",pad=16)
    ax.text(-.275,-2.1,"点大小对应可用配对数，颜色标示 LIANA 在肿瘤池、正常池的检出。横轴是表达效应分数，不是通讯强度或显著性。",fontsize=9,color=MUTED)
    ax.legend(frameon=False,loc="lower right",fontsize=8,ncol=2,markerscale=.9)
    ax.grid(axis="x",color="#e6ecec",lw=.7)
    ax.set_axisbelow(True)
    for spine in ["top","right","left"]:ax.spines[spine].set_visible(False)
    ax.tick_params(axis="y",length=0,pad=6)
    fig.subplots_adjust(left=.42,right=.98,top=.965,bottom=.04)
    fig.savefig(FIG/"10_focus_effects.png",dpi=190,bbox_inches="tight");plt.close(fig)

if __name__=="__main__":
    network()
    focus()
