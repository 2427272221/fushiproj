"""任务 15。仅用位点打分表和三项检验汇总绘图，激活相关替换另列。"""
import os
from pathlib import Path
import warnings

import matplotlib as mpl

mpl.use("Agg")
warnings.filterwarnings("error", message="Glyph .* missing from font.*")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
OUT = ROOT / "results/figures/15_esm_distribution.png"
FONT = os.environ.get("FUSHI_CJK", "/mnt/c/Windows/Fonts/msyh.ttc")
BOLD = os.environ.get("FUSHI_CJK_BOLD", "/mnt/c/Windows/Fonts/msyhbd.ttc")
GROUPS = {
    "hotspot": ("驱动热点", "#AE4526"),
    "nonhotspot": ("同基因非热点", "#426692"),
    "passenger": ("长基因乘客对照", "#00786E"),
}
PAIRS = [
    ("hotspot", "passenger", "热点 vs 乘客"),
    ("hotspot", "nonhotspot", "热点 vs 同基因非热点"),
    ("nonhotspot", "passenger", "同基因非热点 vs 乘客"),
]
EXAMPLES = [("KRAS", "G12C"), ("KRAS", "G12D"), ("KRAS", "G12V"), ("EGFR", "L858R")]
INK, MUTED, RULE = "#142F45", "#4C6375", "#D9E3E8"
W, H = 1600, 900


def number(value):
    return f"{value:.3f}".replace("-", "−")


def q_text(value):
    if value == 0:
        return "0"
    if value >= .001:
        return f"{value:.3g}"
    mantissa, exponent = f"{value:.2e}".split("e")
    return f"{mantissa} × 10$^{{{int(exponent)}}}$"


def main():
    scores = pd.read_csv(TABLES / "15_esm_scores.csv")
    tests = pd.read_csv(TABLES / "15_esm_tests.csv").set_index(["group_a", "group_b"])
    assert tests.index.is_unique and len(tests) == 3
    assert tests.q.between(0, 1).all() and tests.cliffs_delta.between(-1, 1).all()
    # 一种替换对应一行。独立残基只画一次，取统计脚本计算的位点分数。
    sub = scores[scores.group.isin(GROUPS)]
    sites = sub[["gene", "pos", "group", "site_llr"]].drop_duplicates()
    assert not sites.duplicated(["gene", "pos"]).any() and np.isfinite(sites.site_llr).all()
    activation = scores[scores.group == "activation"].set_index(["gene", "variant"])
    assert activation.index.is_unique
    values = {key: sites.loc[sites.group == key, "site_llr"].to_numpy() for key in GROUPS}
    assert all(len(v) >= 30 for v in values.values())
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
    ax.axis("off")
    texts = []

    def label(x, y, text, size=20, color=INK, strong=False, ha="left"):
        fp = FontProperties(fname=BOLD if strong else FONT, size=size * 72 / 100)
        texts.append(ax.text(x, y, text, fontproperties=fp, va="center", ha=ha, color=color))

    def line(x1, y1, x2, y2, color=RULE, width=1):
        ax.plot([x1, x2], [y1, y2], color=color, lw=width, solid_capstyle="round")

    label(60, 42, "TCGA-LUAD   /   MC3 错义突变", 19, "#006D65", True)
    label(1540, 42, "模块 B     任务 15", 18, MUTED, ha="right")
    label(58, 100, "驱动热点、同基因非热点与乘客对照的 ESM2 分数分布", 39, INK, True)
    label(60, 154, "每个点代表一个残基位点。彩色区间覆盖中间 50% 的位点，白线标出中位数。分数越负，模型越不支持该替换。", 21, MUTED)
    line(60, 192, 1540, 192, INK, 1.4)
    left, right = 322, 1100
    label(60, 224, "分组", 18, MUTED, True)
    for x, title in [(252, "位点数"), ((left + right) / 2, "对数似然差 LLR（突变型 − 野生型）"),
                     (1200, "中位数"), (1420, "第 25 至 75 百分位")]:
        label(x, 224, title, 18, MUTED, True, "center")
    line(60, 254, 1540, 254)
    # 共享横轴保留零点，刻度由实际数据范围确定，避免截断尾部。
    lower, upper = min(0, sites.site_llr.min()), max(0, sites.site_llr.max())
    ticks = MaxNLocator(nbins=8, steps=[1, 2, 2.5, 5, 10]).tick_values(lower, upper)

    def xcoord(x):
        return left + (right - left) * (x - ticks[0]) / (ticks[-1] - ticks[0])

    for tick in ticks:
        xx = xcoord(tick)
        line(xx, 255, xx, 569, "#8CA0B1" if tick == 0 else "#E3EAEE", 1.1 if tick == 0 else .8)
        label(xx, 594, f"{tick:g}".replace("-", "−"), 17, MUTED, ha="center")
    rng = np.random.default_rng(15)
    for i, (key, (name, color)) in enumerate(GROUPS.items()):
        y, v = 307 + i * 105, values[key]
        q1, median, q3 = np.quantile(v, [.25, .5, .75])
        label(60, y, name, 21, color, True)
        label(252, y, str(len(v)), 22, INK, ha="center")
        label(1200, y, number(median), 23, color, True, "center")
        label(1420, y, f"{number(q1)}  至  {number(q3)}", 20, INK, ha="center")
        # 散点与四分位区间分层排列，点的垂直偏移只为减少遮挡。
        ax.scatter(xcoord(v), y + rng.uniform(-31, 4, len(v)), s=45, color=color,
                   alpha=.75, edgecolors="white", linewidths=.55, zorder=3)
        ax.add_patch(plt.Rectangle((xcoord(q1), y + 16), xcoord(q3) - xcoord(q1),
                                   16, facecolor=color, lw=0, zorder=3))
        ax.plot([xcoord(median)] * 2, [y + 16, y + 32], color="white", lw=2.4, zorder=4)
        line(60, y + 52, 1540, y + 52)
        print(name, "位点数", len(v), "Q1、中位数、Q3", np.round([q1, median, q3], 4))

    ax.add_patch(plt.Rectangle((60, 629), 1480, 119, facecolor="#F0F5F8", lw=0))
    label(80, 662, "Mann–Whitney U", 21, INK, True)
    label(80, 709, "三项比较经 BH 校正", 18, MUTED)
    for i, (a, b, name) in enumerate(PAIRS):
        row = tests.loc[(a, b)]
        x = 350 + 409 * i
        line(x - 20, 649, x - 20, 728, "#C9D8DF")
        label(x, 662, name, 20, INK, True)
        label(x, 709, f"q = {q_text(row.q)}", 20, INK, True)
        label(x + 207, 709, f"Cliff’s δ = {number(row.cliffs_delta)}", 18, MUTED)
    label(60, 782, "Cliff’s δ 小于 0 表示前组分数倾向更低。长基因对照取自 TTN 和 MUC16，模型分数不能直接判定临床致病性。", 18, MUTED)
    line(60, 815, 1540, 815)
    label(60, 855, "激活相关替换示例", 20, INK, True)
    label(248, 855, "仅展示，不参与判定", 17, MUTED)
    for i, key in enumerate(EXAMPLES):
        score = activation.loc[key, "llr"]
        assert np.isfinite(score)
        x = 470 + i * 272
        label(x, 855, " ".join(key), 19, MUTED)
        label(x + 217, 855, number(score), 21, INK, True, "right")

    # 检查文字边界、重叠及成图比例。
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = []
    for obj in texts:
        box = obj.get_window_extent(renderer)
        assert 0 < box.x0 < box.x1 < W and 0 < box.y0 < box.y1 < H, obj.get_text()
        assert all(not box.overlaps(other) for other in boxes), obj.get_text()
        boxes.append(box)
    OUT.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(OUT, dpi=175, facecolor="white")
    plt.close(fig)
    with Image.open(OUT) as im:
        assert im.width * 9 == im.height * 16
        print("图像大小", im.size, "文字框", len(boxes), "无截断或重叠，主图位点数", len(sites))
        im.verify()


if __name__ == "__main__":
    main()
