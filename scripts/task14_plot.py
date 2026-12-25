"""任务 14。只用汇总数据绘制三队列效应对照图，不读取患者明细。"""
from pathlib import Path
import os
import warnings
import matplotlib as mpl

mpl.use("Agg")
warnings.filterwarnings("error", message="Glyph .* missing from font.*")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
data = pd.read_csv(ROOT / "results/tables/14_replication.csv").set_index(["analysis", "target"])
out = ROOT / "results/figures/14_replication.png"
font = os.environ.get("FUSHI_CJK", "/mnt/c/Windows/Fonts/msyh.ttc")
bold = os.environ.get("FUSHI_CJK_BOLD", "/mnt/c/Windows/Fonts/msyhbd.ttc")
W, H = 1440, 946
fig = plt.figure(figsize=(W/100, H/100), dpi=100, facecolor="white")
ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
ax.axis("off")
ink, muted, rule = "#142F45", "#4C6375", "#D9E3E8"
main, ref, extra = "#006D65", "#596E85", "#8E522A"
texts = []


def label(x, y, text, size=19, color=ink, strong=False, ha="left", right=W-32):
    fp = FontProperties(fname=bold if strong else font, size=size*72/100)
    obj = ax.text(x, y, text, fontproperties=fp, color=color, va="center", ha=ha)
    texts.append((obj, right))


def line(x1, y1, x2, y2, color=rule, width=1.0):
    ax.plot([x1, x2], [y1, y2], color=color, linewidth=width, solid_capstyle="round")


def position(delta):
    return 714 + 102 * delta


def q_text(q):
    if q >= .001:
        return f"{q:.5f}".rstrip("0")
    exp = int(np.floor(np.log10(q)))
    return f"{q/10**exp:.2f} × 10$^{{{exp}}}$"


primary = data.loc["GSE154826"]
assert len(primary) == 3 and primary.direction_match.all() and (primary.q_bh < .05).all()
assert primary.pairs.eq(23).all() and primary.n_concordant.eq(22).all()
label(54, 40, "肺腺癌  /  配对单细胞分析", 18, main, True)
label(1386, 40, "任务 14     跨队列复现", 17, muted, ha="right")
label(52, 94, "肿瘤中 Treg、B 谱系相对升高，NK 相对降低", 39, ink, True)
label(54, 151, "GSE154826 的 23 对有效配对中，三项均达到预设方向，每项各有 22 对同向，三项 q 均小于 0.05。", 21, muted)
line(54, 192, 1386, 192, ink, 1.4)
for x, title in [(56, "目标"), (212, "队列"), (383, "配对数")]:
    label(x, 226, title, 17, muted, True, "center" if x == 383 else "left")
label(665, 224, "配对 ΔCLR 中位数（肿瘤 − 正常肺）", 17, muted, True, "center")
for x, title in [(954, "ΔCLR"), (1101, "BH q"), (1295, "同向患者")]:
    label(x, 226, title, 17, muted, True, "center")
for v in [-2, -1, 0, 1]:
    label(position(v), 259, str(v).replace("-", "−"), 16, muted, ha="center")
line(54, 279, 1386, 279)
series = [("GSE131907", ref, "o"), ("GSE154826", main, "o"), ("UKIM-V", extra, "D")]
for i, (target, name, direction) in enumerate([("Treg", "Treg", "预期升高"),
                                               ("NK", "NK", "预期降低"),
                                               ("B_lineage", "B 谱系", "预期升高")]):
    y = 279 + i * 165
    ax.add_patch(plt.Rectangle((194, y + 59), 1192, 47, color="#EAF6F3", lw=0))
    label(55, y+66, name, 24, ink, True)
    label(56, y+99, direction, 16, muted)
    for v in [-2, -1, 0, 1]:
        line(position(v), y+5, position(v), y+160, "#8498A9" if v == 0 else "#DDE7EB", 1 if v == 0 else .65)
    for j, (study, color, marker) in enumerate(series):
        row = data.loc[(study, target)]
        yy = y + 34 + 48.5*j
        value, n, k = row.median_delta_clr, int(row.pairs), int(row.n_concordant)
        focus = j == 1
        x = position(value)
        assert 439 < x < 880
        label(212, yy, study, 18, color, focus, right=350)
        label(383, yy, str(n), 19, color, focus, "center", right=418)
        line(position(0), yy, x, yy, color, 2.6 if focus else 1.6)
        ax.scatter(x, yy, s=94 if focus else 64, marker=marker, facecolors=color if focus else "white",
                   edgecolors=color, linewidths=1.8, zorder=4)
        label(954, yy, f"{value:+.3f}".replace("-", "−"), 20, color, focus, "center", right=1015)
        label(1101, yy, q_text(row.q_bh), 18, color, focus, "center", right=1180)
        label(1295, yy, f"{k}/{n}  ({k/n:.1%})", 18, color, focus, "center", right=1386)
    line(54, y+165, 1386, y+165)

label(54, 811, "绿色高亮标示主复现队列。GSE131907 为原队列，UKIM-V 为补充队列。横线连接零点与中位数，线长表示效应大小。", 17, muted)
label(54, 850, "四组分包括 Treg、NK、B 谱系（含浆细胞）和其余。每个队列分别做双侧精确 Wilcoxon 符号秩检验，对三项目标做 BH 校正。", 17, muted)
label(54, 889, "主队列多数样本经过免疫富集。NK 按作者精细标签定义，排除 NK 样 T 细胞。结果仅反映回收细胞中的相对组成。", 17, muted)

# 检查文字边界及相互重叠，避免不同字体导致截断。
fig.canvas.draw()
renderer = fig.canvas.get_renderer()
boxes = []
for obj, right in texts:
    box = obj.get_window_extent(renderer)
    assert box.x0 > 0 and box.y0 > 0 and box.x1 < right and box.y1 < H, obj.get_text()
    assert all(not box.overlaps(old) for old in boxes), obj.get_text()
    boxes.append(box)
fig.savefig(out, dpi=175, facecolor="white")
plt.close(fig)
with Image.open(out) as im:
    print("图像大小", im.size, "文字框", len(boxes), "无截断或重叠，数据点", 9)
    im.verify()
