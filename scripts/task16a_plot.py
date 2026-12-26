"""任务 16A。并排呈现标记、配对变化和肿瘤配体贡献，保留三种量的不同分母。"""
from pathlib import Path
import os
import warnings

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "results/tables"
OUT = ROOT / "results/figures/16a_macrophage_states.png"
FONT = os.environ.get("FUSHI_CJK", "/mnt/c/Windows/Fonts/msyh.ttc")
BOLD = os.environ.get("FUSHI_CJK_BOLD", "/mnt/c/Windows/Fonts/msyhbd.ttc")
INK, MUTED, RULE = "#142F45", "#4C6375", "#CFDDE3"
TEAL, BLUE, WARM = "#006F62", "#365A94", "#A64020"
NAMES = ["FABP4 / MARCO", "TMSB4X / FTH1", "IER3 / NFKBIA", "F13A1 / FOLR2", "INHBA / PDLIM1",
         "APOE / PLA2G7", "S100A8 / VCAN", "RPLP1 / RPL13", "CD9 / LGALS3"]
W, H = 1600, 1044


def main():
    warnings.filterwarnings("error", message="Glyph .* missing from font.*")
    sub = pd.read_csv(TAB / "16a_subgroups.csv").set_index("cluster", verify_integrity=True)
    assert sub.index.tolist() == list(range(9)) and sub.cells.sum() == 18993
    cols = ["hla_mean_z", "angio_mean_z", "reg_mean_z", "lipid_mean_z"]
    genes = ["IL10", "VEGFA", "VEGFB", "CXCL9"]
    share = sub[[f"tumor_{gene}_share_pct" for gene in genes]]
    np.testing.assert_allclose(share.sum(), 100)
    effect = sub.median_delta_clr_tumor_minus_normal
    assert (sub.q_bh < .05).sum() == 8 and effect.abs().max() < 3
    fig = plt.figure(figsize=(W/100,H/100), dpi=100, facecolor="white")
    ax = fig.add_axes([0,0,1,1], xlim=(0,W), ylim=(H,0))
    ax.axis("off")
    texts = []

    def text(x, y, value, size=19, color=INK, bold=False, anchor="left"):
        fp = FontProperties(fname=BOLD if bold else FONT, size=size*72/100)
        texts.append(ax.text(x,y,value,fontproperties=fp, color=color, va="center",ha=anchor,zorder=4))

    def hr(y, color=RULE):
        ax.plot([54,1546],[y,y],color=color,lw=1,zorder=0)

    def cell(x, y, val, bound, color, bold):
        level = min(abs(val)/bound, 1)
        rgb = np.array(mpl.colors.to_rgb(color))
        fill = 1-(1-rgb)*(.048+.92*level)
        ax.add_patch(Rectangle((x-46,y-26),92,52,fc=fill,lw=0))
        msg = (f"{val:+.2f}" if bound < 2 else f"{val:.1f}").replace("-", "−")
        text(x,y,msg,19,"white" if level > .69 else INK,bold,"center")

    text(54,42,"肺腺癌  /  单细胞图谱",18,TEAL,True)
    text(1546,42,"任务 16A     巨噬细胞亚群",18,MUTED,anchor="right")
    text(52,95,"H2 和 H3 在巨噬细胞中的相对占比上升",39,INK,True)
    totals = share.loc[[2,3]].sum().to_numpy()
    text(54,147,f"在全部肿瘤样本的巨噬细胞中，两群合计贡献 IL10 表达的 {totals[0]:.1f}%、VEGFA 的 {totals[1]:.1f}% 和 CXCL9 的 {totals[3]:.1f}%。",21,MUTED)
    hr(186,INK)
    text(54,226,"代表标记",23,INK,True)
    text(504,226,"功能标记组均值",23,INK,True,"center")
    text(895,226,"配对 ΔCLR",23,INK,True,"center")
    text(1354,226,"肿瘤池表达份额（%）",23,INK,True,"center")
    text(54,270,"Harmony 0.8",17,MUTED)
    for j, label in enumerate(["抗原呈递", "血管生成", "免疫抑制", "脂质代谢"]):
        text(360+96*j,270,label,17,MUTED,anchor="center")
    for j, gene in enumerate(genes):
        text(1210+96*j,270,gene,17,MUTED,True,"center")
    text(748,270,"中位数",17,MUTED,anchor="center")
    text(1092,270,"BH q",17,MUTED,anchor="center")
    for tick in (-3,0,3):
        x = 920+36*tick
        text(x,270,str(tick).replace("-", "−"),16,MUTED,anchor="center")
        ax.plot([x,x],[301,799],lw=1.1 if tick==0 else .65,c=MUTED if tick==0 else RULE,zorder=1)
    for k, r in sub.iterrows():
        y = 326+56*k
        if k in (2,3):
            ax.add_patch(Rectangle((54,y-24),5,48,fc=WARM,lw=0))
        text(68,y,f"H{k}",20,INK,True)
        text(118,y,NAMES[k],17,INK)
        for j, col in enumerate(cols):
            cell(360+96*j,y,r[col],1.,TEAL if r[col]>=0 else BLUE,sub[col].idxmax()==k)
        v = effect[k]
        color = TEAL if v>0 else BLUE
        text(748,y,f"{v:+.2f}".replace("-", "−"),19,color,True,"center")
        ax.plot([920,920+36*v],[y,y],lw=4,solid_capstyle="round",color=color,zorder=2)
        ax.scatter(920+36*v,y,s=54,lw=1.5,edgecolor=color,facecolor=color if r.q_bh<.05 else "white",zorder=3)
        text(1092,y,f"{r.q_bh:.4f}",17,INK if r.q_bh<.05 else MUTED,False,"center")
        for j, val in enumerate(share.loc[k]):
            cell(1210+96*j,y,val,55.,WARM,share.iloc[:,j].idxmax()==k)
    hr(824,INK)
    text(54,864,"左侧显示 18,993 个巨噬细胞中各亚群的标记组平均 Z 值。绿色高于总体，蓝色低于总体，色阶在 ±1 截断。工作命名另要求组内关键标记符合组合条件。",17,MUTED)
    text(54,907,"中间为 10 对手术样本的肿瘤减正常肺。每份样本以巨噬细胞为分母，实心点表示分区内 BH q < 0.05，空心点表示未达阈值。",17,MUTED)
    text(54,950,"右侧按 15 份肿瘤样本的巨噬细胞汇总 log1p(CP10k)，每列合计 100%（四舍五入前）。颜色越深，贡献越高。表达份额同时受亚群丰度和表达强度影响。",17,MUTED)
    text(54,993,"H2 和 H3 的 VEGFA 份额相近。仅看配对肿瘤样本时，两者的次序反转。亚群编号仅用于本次展示，功能名称仍需独立验证。",17,INK,True)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = []
    for obj in texts:
        box = obj.get_window_extent(renderer)
        assert box.x0 > 0 and box.x1 < W-20 and box.y0 > 0 and box.y1 < H, obj.get_text()
        assert not any(box.overlaps(old) for old in boxes),obj.get_text()
        boxes.append(box)
    OUT.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(OUT,dpi=175,facecolor="white")
    plt.close(fig)
    with Image.open(OUT) as im:
        print(OUT.name, im.size, "已核对文字框",len(boxes))
        im.verify()


if __name__ == "__main__":
    main()
