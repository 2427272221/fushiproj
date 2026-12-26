"""任务 16C。只读汇总表绘制单因素参数敏感性图。"""
import os
from pathlib import Path
import warnings

import matplotlib as mpl

mpl.use("Agg")
warnings.filterwarnings("error", message="Glyph .* missing from font.*")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
OUT = ROOT / "results/figures/16c_sensitivity.png"
FONT = os.environ.get("FUSHI_CJK", "/mnt/c/Windows/Fonts/msyh.ttc")
BOLD = os.environ.get("FUSHI_CJK_BOLD", "/mnt/c/Windows/Fonts/msyhbd.ttc")
INK, MUTED, RULE = "#142F45", "#4C6375", "#CFDDE3"
UP, DOWN, WARN = "#006F62", "#365A94", "#A64020"
W = 1600
BRIEF = {
    "Treg": "Treg",
    "B 谱系": "B 谱系",
    "肿瘤上皮（工作注释）": "肿瘤上皮（工作注释）",
    "NK/细胞毒 T 混合簇": "NK / 细胞毒 T 混合群",
    "巨噬细胞": "巨噬细胞",
    "炎症单核细胞": "炎症单核细胞",
    "AT1": "AT1",
}
COLS = {"baseline": "定版", "pc20": "20 PC", "pc50": "50 PC",
        "res06": "分辨率 0.6", "res10": "分辨率 1.0", "hvg2000": "2,000 HVG"}


def main():
    stats = pd.read_csv(TABLES / "16c_summary.csv").set_index("setting")
    data = pd.read_csv(TABLES / "16c_effects.csv")
    data = data.loc[data.target].set_index(["setting", "cell_type"])
    assert stats.index.is_unique and data.index.is_unique
    assert stats.index.tolist() == list(COLS) and len(data) == len(COLS) * len(BRIEF)
    for k, row in stats.iterrows():
        assert data.loc[k].direction_match.sum() == row.n_direction_match
        assert data.loc[k].q_lt_05.sum() == row.n_q_lt_05
        assert data.loc[k].match_and_q_lt_05.sum() == row.n_match_and_q_lt_05
    alt = stats.drop(index="baseline")
    total, concordant, significant, supported = (int(alt[key].sum()) for key in (
        "n_evaluable", "n_direction_match", "n_q_lt_05", "n_match_and_q_lt_05"))
    # 七项以外若还有大类无法单独评估，也在图中逐档列明，避免漏报参照改变。
    missing = {}
    for key, value in alt.missing_types.dropna().items():
        missing.setdefault(value, []).append(COLS[key])
    extra = [f"{value} 在{'、'.join(keys)} 下没有独立映射簇，无法单独评估。该项不计入分母，也不作零效应处理。"
             for value, keys in missing.items()]
    H = 1262 + len(extra)*37
    fig = plt.figure(figsize=(W/100, H/100), dpi=100, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
    ax.axis("off")
    labels = []

    def text(x, y, value, size=19, color=INK, bold=False, center=False, width=None):
        fp = FontProperties(fname=BOLD if bold else FONT, size=size*72/100)
        obj = ax.text(x, y, value, fontproperties=fp, color=color, va="center",
                      ha="center" if center else "left")
        labels.append((obj, width))

    def line(y, color=RULE):
        ax.plot([54, 1546], [y, y], color=color, lw=1)

    text(54, 42, "肺腺癌  /  单细胞图谱", 18, UP, True)
    text(1302, 42, "任务 16C     参数敏感性", 18, MUTED)
    text(52, 95, f"五档参数下，{concordant}/{total} 项可评比较保持方向，{supported} 项满足完整稳健判据", 38, INK, True)
    text(54, 148, "定版采用 30 个主成分、Leiden 分辨率 0.8、3,000 个高变基因。其余各列只变动所列参数，均固定 Harmony θ = 2。", 21, MUTED)
    line(188, INK)
    text(54, 226, "七项配对组成结论", 23, INK, True)
    text(54, 266, "肿瘤相对正常肺，10 对", 18, MUTED)
    w = 202
    for i, (key, heading) in enumerate(COLS.items()):
        x = 433 + w * i
        r = stats.loc[key]
        text(x, 214, heading, 22, UP if i == 0 else INK, True, True)
        text(x, 245, f"{r.n_clusters} 簇   /   {r.family_size} 类", 17, MUTED, center=True)
        for offset, label in ((-55, "ΔCLR"), (17, "BH q"), (75, "稳健")):
            text(x+offset, 278, label, 16, MUTED, center=True)
        for j, (cell, label) in enumerate(BRIEF.items()):
            y = 318 + 47*j
            if i == 0:
                text(55, y, label, 20, width=257)
            item = data.loc[key, cell]
            value = item.clr_effect
            if pd.isna(value):
                assert item.mapped_cells == 0 and pd.isna(item.q_bh)
                bg = "#F1F3F6"
            else:
                color = UP if value > 0 else DOWN
                bg = "#DCF1EB" if value > 0 else "#E1EAF7"
                if not item.direction_match:
                    bg, color = "#FBEAE3", WARN
            ax.add_patch(Rectangle((x-w/2+2, y-22), w-4, 44, lw=0, color=bg))
            if pd.isna(value):
                text(x, y, "不可单独评估", 18, MUTED, center=True)
                continue
            # 分开标注配对方向、校正显著性和三种比较的完整判据。
            text(x-55, y, f"{value:+.2f}".replace("-", "−"), 20, color, True, True, 68)
            q_color = INK if item.q_lt_05 else WARN
            text(x+17, y, f"{item.q_bh:.3f}", 18, q_color, not item.q_lt_05, True, 64)
            ok = item.match_and_q_lt_05
            text(x+75, y, "是" if ok else "否", 17, color if ok else WARN, True, True)
        for y, field in ((652, "n_direction_match"), (694, "n_q_lt_05"), (736, "n_match_and_q_lt_05")):
            text(x, y, f"{r[field]} / {r.n_evaluable}", 20, INK, True, True)
        text(x, 815, f"簇 {r.c3_match}    /    {r.jaccard_c3:.3f}", 19, INK, True, True)
        text(x, 863, f"{r.author_nk_pct:.1f} / {r.author_t_pct:.1f}", 20, INK, center=True)
        text(x, 911, f"{r.nkg7_gnly_cd3_pct:.1f} / {r.nkg7_gnly_no_cd3_pct:.1f}", 20, INK, center=True)
        text(x, 959, "保留" if r.mixed_10 else "未达判据", 20, UP if r.mixed_10 else WARN, True, True)
    text(55, 652, "配对方向一致 / 可评项", 19, INK, True)
    text(55, 694, "配对 BH q < 0.05 / 可评项", 19, INK, True)
    text(55, 736, "满足完整稳健判据 / 可评项", 19, INK, True)
    line(774)
    text(54, 815, "原簇 3 的匹配簇 / Jaccard", 20, INK, True)
    text(55, 863, "作者标为 NK / T（%）", 19)
    text(55, 911, "CD3 检出 / 未检出（%）", 19)
    text(55, 959, "单簇混合特征", 19, INK, True)
    line(1000, INK)
    text(54, 1038, "ΔCLR 为配对差中位数。绿色表示相对上升，蓝色表示相对下降。每档按可辨大类计算 CLR 和 BH 校正，橙色标出未过阈值的 q 值。", 18, MUTED)
    text(54, 1075, f"五个替代档共 {significant} 项配对 BH q < 0.05。完整稳健判据还要求配对和两项补充比较的方向均与定版一致。定版列不计入合计。", 18, MUTED)
    for j, value in enumerate(extra):
        text(54, 1112+37*j, value, 18, WARN, True)
    line(H-126)
    text(54, H-87, "选择与原簇 3 的 Jaccard 最大的单簇。CD3 行先要求同时检出 NKG7 和 GNLY，再按是否检出 CD3D 或 CD3E 分组，分母为整个匹配簇。", 18, MUTED)
    text(54, H-48, "混合特征要求 Jaccard ≥ 0.50，作者 NK、作者 T 及 CD3 行的两组各占全簇至少 10%。同簇混合不能证明单细胞具有双重谱系。", 18, MUTED)

    # 逐一检查字体、边界与文字交叠。单独回读 PNG，捕获导出错误。
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = []
    for obj, width in labels:
        box = obj.get_window_extent(renderer)
        assert box.x0 > 0 and box.y0 > 0 and box.x1 < W-30 and box.y1 < H, obj.get_text()
        assert width is None or box.width < width, obj.get_text()
        assert all(not box.overlaps(prev) for prev in boxes), obj.get_text()
        boxes.append(box)
    tmp = OUT.with_suffix(".tmp.png")
    fig.savefig(tmp, dpi=175, facecolor="white")
    plt.close(fig)
    with Image.open(tmp) as im:
        print(OUT.name, im.size, "文字框", len(boxes), "无截断或重叠，调参同向", concordant, "/", total)
        im.verify()
    tmp.replace(OUT)


if __name__ == "__main__":
    main()
