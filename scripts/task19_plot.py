"""任务 19。相同细胞、相同配色，分别展示定版与冻结模型的 UMAP。"""
import os
import warnings

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Circle, Rectangle
import h5py
import numpy as np
import pandas as pd
from PIL import Image

from task19_prepare import ROOT, SOURCE, LOCAL, TABLE, read_obs

FONT = os.environ.get("FUSHI_CJK", "/mnt/c/Windows/Fonts/msyh.ttc")
BOLD = os.environ.get("FUSHI_CJK_BOLD", "/mnt/c/Windows/Fonts/msyhbd.ttc")
OUT = ROOT / "results/figures/19_foundation_umap.png"
W, H = 2000, 1480
INK, MUTED, RULE, TEAL = "#132F46", "#496274", "#CCDCE2", "#006F62"
PALETTE = {
    "T lymphocytes": ("T 细胞", "#2258B4"),
    "NK cells": ("NK 细胞", "#EA601D"),
    "B lymphocytes": ("B 细胞", "#A451A0"),
    "Myeloid cells": ("髓系细胞", "#128A78"),
    "Epithelial cells": ("上皮细胞", "#D19B26"),
    "Fibroblasts": ("成纤维细胞", "#6F9243"),
    "Endothelial cells": ("内皮细胞", "#43A6CD"),
    "MAST cells": ("肥大细胞", "#AD365C"),
}


def main():
    warnings.filterwarnings("error", message="Glyph .* missing from font.*")
    metrics = pd.read_csv(TABLE / "19_metrics.csv").set_index("space", verify_integrity=True)
    with h5py.File(SOURCE) as f, np.load(LOCAL / "embedding.npz") as d:
        obs = read_obs(f).iloc[d["rows"]]
    assert metrics.n_cells.eq(len(obs)).all() and set(obs.Cell_type) == set(PALETTE)
    colors = np.array([PALETTE[key][1] for key in obs.Cell_type])
    order = np.random.default_rng(19).permutation(len(obs))
    fig = plt.figure(figsize=(W/100, H/100), dpi=100, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
    ax.axis("off")
    artists = []

    def txt(x, y, value, size, color=INK, bold=False, align="left"):
        fp = FontProperties(fname=BOLD if bold else FONT, size=size*72/100)
        artists.append(ax.text(x, y, value, color=color, fontproperties=fp, ha=align, va="center"))

    def rule(y, color=RULE):
        ax.plot([64, W-64], [y, y], color=color, lw=1.25)

    txt(64, 48, "肺腺癌   /   单细胞图谱", 23, TEAL, True)
    txt(W-64, 48, "模块 D     任务 19", 23, MUTED, align="right")
    txt(62, 116, "同一批细胞在两种表征空间中的分布", 51, bold=True)
    txt(64, 184, f"GSE131907    ·    {len(obs):,} 个细胞    ·    {obs.Sample.nunique()} 份样本    ·    按作者大类着色，图例列出各类细胞数", 25, MUTED)
    for i, (key, (label, color)) in enumerate(PALETTE.items()):
        x, y = 80+469*(i % 4), 248+50*(i//4)
        ax.add_patch(Circle((x, y), 11, color=color))
        txt(x+25, y, f"{label}   {obs.Cell_type.eq(key).sum():,}", 24)
    rule(345, INK)
    ax.plot([W/2, W/2], [380, 1350], lw=1, c=RULE)
    for j, (name, title, caption) in enumerate([
        ("Harmony", "HVG + PCA + Harmony", "定版   /   3,000 个高变基因，30 个主成分"),
        ("Geneformer", "Geneformer V1-10M", "零样本   /   第五层均值池化，256 维")]):
        left = 64+970*j
        row = metrics.loc[name]
        txt(left, 402, title, 35, bold=True)
        txt(left, 455, caption, 23, MUTED)
        with np.load(LOCAL / f"{name}_result.npz") as d:
            np.testing.assert_array_equal(d["names"], obs.index)
            xy = d["xy"]
        assert xy.shape == (len(obs), 2) and np.isfinite(xy).all()
        panel = fig.add_axes([left/W, (H-1152)/H, 900/W, 650/H], aspect="equal")
        panel.scatter(xy[order, 0], xy[order, 1], c=colors[order],
                      s=3.1 if len(obs) > 20000 else 6.5, alpha=.74, lw=0, rasterized=True)
        panel.margins(.035)
        panel.axis("off")
        ax.add_patch(Rectangle((left, 1182), 900, 162, color="#F0F6F7", lw=0))
        for col, (label, val) in enumerate([
            ("排除同样本", f"{row.cross_sample_accuracy_pct:.2f}%"),
            ("普通投票", f"{row.knn_accuracy_pct:.2f}%"),
            ("作者大类 ARI", f"{row.ari_vs_author:.4f}"),
            ("NK 同型权重", f"{row.nk_same_type_pct:.2f}%"),
            ("同样本权重", f"{row.same_sample_pct:.2f}%"),
            ("Leiden 簇数", f"{row.n_clusters:.0f}")]):
            xpos = left+75+col*150
            txt(xpos, 1228, label, 20, MUTED, align="center")
            txt(xpos, 1290, val, 30, INK, True, "center")
        print(name, "点数", len(xy), "UMAP 范围", xy.min(0), xy.max(0))
    rule(1380)
    txt(64, 1428, "前两项为高维空间中 15 近邻投票准确率。权重与聚类基于高维邻居图。两图分别拟合，方向和岛间距离不可跨图比较。", 24, MUTED)
    fig.canvas.draw()
    boxes = [t.get_window_extent(fig.canvas.get_renderer()) for t in artists]
    for i, box in enumerate(boxes):
        assert 0 <= box.x0 < box.x1 <= W and 0 <= box.y0 < box.y1 <= H, artists[i].get_text()
        for j in range(i):
            assert not box.overlaps(boxes[j]), (artists[i].get_text(), artists[j].get_text())
    OUT.parent.mkdir(exist_ok=True, parents=True)
    temp = OUT.with_suffix(".tmp.png")
    fig.savefig(temp, dpi=150, facecolor="white")
    plt.close(fig)
    with Image.open(temp) as im:
        assert im.size == (3000, 2220)
        rgb = im.convert("RGB")
        for x in [64, 1034]:
            panel = np.asarray(rgb.crop((int(1.5*x), 753, int(1.5*(x+900)), 1728)))
            assert (panel.min(2) < 210).sum() > 15000
        im.thumbnail((1200, 888))
        im.save(LOCAL / "preview.png")
    temp.replace(OUT)
    print(OUT.name, "3000 × 2220，文字均无叠盖，点图区已核对")


if __name__ == "__main__":
    main()
