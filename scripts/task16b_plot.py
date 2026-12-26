"""任务 16B。按实际 θ 档位画混合、参考标签保留和聚类一致性，另列未校正图。"""
import os
from pathlib import Path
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
TABLES = ROOT / "results/tables"
OUT = ROOT / "results/figures/16b_harmony_tradeoff.png"
FONT = os.environ.get("FUSHI_CJK", "/mnt/c/Windows/Fonts/msyh.ttc")
BOLD = os.environ.get("FUSHI_CJK_BOLD", "/mnt/c/Windows/Fonts/msyhbd.ttc")
INK, MUTED, RULE = "#142F45", "#4C6375", "#CFDDE3"
TEAL, BLUE, AMBER = "#006F62", "#365A94", "#AD431E"
W, H = 1600, 1220
DIMS = ["same_sample_pct", "same_type_pct", "nk_same_type_pct", "ari_vs_final"]


def main():
    warnings.filterwarnings("error", message="Glyph .* missing from font.*")
    frame = pd.read_csv(TABLES / "16b_benchmark.csv").set_index("setting", verify_integrity=True)
    assert frame.index.tolist() == ["raw", "theta05", "theta1", "baseline", "theta4", "theta8"]
    assert frame.n_cells.eq(96699).all() and frame.pcs.eq(30).all()
    assert frame.hvg.eq(3000).all() and frame.resolution.eq(.8).all()
    assert np.isnan(frame.loc["raw", "theta"]) and frame.loc["baseline", "ari_vs_final"] == 1
    ref = pd.read_csv(TABLES / "04b_batch_diagnostics_pc030.csv").set_index("group")
    for name, prefix in (("raw", "before_"), ("baseline", "after_")):
        refvals = [ref.at["all", prefix+"same_sample_pct"], ref.at["all", prefix+"same_type_pct"],
                   ref.at["NK cells", prefix+"same_type_pct"]]
        np.testing.assert_allclose(frame.loc[name, DIMS[:3]], refvals, rtol=0, atol=6e-7)
    h = frame.drop("raw").sort_values("theta")
    np.testing.assert_array_equal(h.theta, [.5, 1, 2, 4, 8])
    change = frame.loc["baseline", DIMS[:3]] - frame.loc["raw", DIMS[:3]]
    print("定版相对未校正变化，百分点", change.round(5).to_dict())
    # 三项邻居指标分别比较。定版与自身的 ARI 恒为 1，不用作选择参数的依据。
    better = (h[DIMS[:3]]-frame.loc["baseline", DIMS[:3]]) * [-1, 1, 1]
    print("三项权重均优于定版的 θ", h.loc[better.gt(0).all(axis=1), "theta"].tolist())
    fig = plt.figure(figsize=(W/100, H/100), dpi=100, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
    ax.axis("off")
    texts = []

    def text(x, y, s, size=19, color=INK, bold=False, align="left"):
        font = FontProperties(fname=BOLD if bold else FONT, size=size*72/100)
        texts.append(ax.text(x, y, s, fontproperties=font, va="center", ha=align, color=color, zorder=6))

    def hr(y, color=RULE):
        ax.plot([54, W-54], [y, y], c=color, lw=1)

    text(54, 42, "肺腺癌  /  单细胞图谱", 18, TEAL, True)
    text(W-54, 42, "任务 16B     Harmony 基准", 18, MUTED, align="right")
    text(52, 95, "样本混合改善的同时，NK 同型邻居权重下降", 39, INK, True)
    text(54, 147, f"定版相对未校正图，同样本权重下降 {abs(change.iloc[0]):.2f} 个百分点，同大类和 NK 同型权重分别下降 {abs(change.iloc[1]):.2f} 和 {abs(change.iloc[2]):.2f} 个百分点。", 21, MUTED)
    hr(184, INK)
    panels = [("同样本邻居权重（%）", "越低，样本混合越多", TEAL),
              ("同大类邻居权重（%）", "越高，作者大类保留越多", BLUE),
              ("NK 同型邻居权重（%）", "越高，NK 局部边界越清晰", BLUE),
              ("与定版聚类的 ARI", "定版与自身比较为 1", INK)]
    for i, (title, subtitle, color) in enumerate(panels):
        x0, y0 = 54 + 776*(i % 2), 226 + 316*(i // 2)
        text(x0, y0, title, 24, INK, True)
        text(x0+708, y0, subtitle, 17, MUTED, align="right")
        values = h[DIMS[i]].to_numpy()
        span = values.max()-values.min()
        step = .05 if i == 3 else .5
        lo, hi = np.floor(values.min()/step)*step, np.ceil(values.max()/step)*step
        if i == 3:
            hi = 1.
        assert span > 0 and hi > lo
        xs = x0+112+np.log2(h.theta.to_numpy()/.5)*136
        ys = y0+227 - 142*(values-lo)/(hi-lo)
        # 纵轴局部放大，实际数值直接标在点旁，未校正图不占用 θ 轴上的位置。
        for frac in (0, .5, 1):
            y = y0+227-142*frac
            ax.plot([x0+64, x0+707], [y, y], color=RULE, lw=.85, zorder=0)
            text(x0+53, y, f"{lo+(hi-lo)*frac:.2f}", 15, MUTED, align="right")
        ax.plot([xs[2], xs[2]], [y0+53, y0+237], c=AMBER, lw=1, alpha=.55, ls=(0,(3,4)))
        ax.plot(xs, ys, lw=2.4, color=color, zorder=2)
        for k, (x, y, val, t) in enumerate(zip(xs, ys, values, h.theta, strict=True)):
            active = k == 2
            c = AMBER if active else color
            ax.scatter(x, y, s=99 if active else 70, color=c, edgecolors="white", linewidths=1.4, zorder=4)
            text(x, y-24, f"{val:.3f}" if i == 3 else f"{val:.2f}", 19, c, True, "center")
            text(x, y0+260, "2  定版" if active else f"{t:g}", 17, AMBER if active else MUTED, active, "center")
        text(x0+30, y0+260, "θ", 19, INK, True)
    hr(826, INK)
    text(54, 864, "六档对照", 22, INK, True)
    row_labels = ["未校正", "θ = 0.5", "θ = 1", "θ = 2   定版", "θ = 4", "θ = 8"]
    for j, label in enumerate(row_labels):
        x = 448 + 196*j
        if j == 3:
            ax.add_patch(Rectangle((x-94, 835), 188, 234, color="#FFF1E8", lw=0, zorder=-1))
        text(x, 864, label, 20, AMBER if j == 3 else INK, True, "center")
    for i, (key, label) in enumerate(zip(DIMS+["n_clusters"], ["同样本权重", "同大类权重", "NK 同型权重", "相对定版 ARI", "Leiden 簇数"], strict=True)):
        y = 908 + 36*i
        text(54, y, label, 18, INK)
        for j, v in enumerate(frame[key]):
            msg = f"{v:.2f}%" if i < 3 else (f"{v:.3f}" if i == 3 else f"{int(v)}")
            text(448+196*j, y, msg, 19, AMBER if j == 3 else INK, j == 3, "center")
    hr(1084, INK)
    text(54, 1118, "96,699 个细胞，26 份样本。固定 3,000 个高变基因、30 个主成分、15 个邻居和 Leiden 分辨率 0.8。每个细胞的去自环连通权重先归一化，再等权平均。", 17, MUTED)
    text(54, 1156, "横轴为 Harmony 的多样性惩罚参数 θ，等距对应翻倍。曲线只连接五个实测点，各图纵轴范围不同。未校正图单列在表内。", 17, MUTED)
    text(54, 1194, "同大类使用作者注释，NK 同型仅对作者标为 NK 的 8,393 个细胞求平均。ARI 衡量与定版分簇的一致性，不能独立验证生物学准确度。", 17, MUTED)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = []
    for obj in texts:
        box = obj.get_window_extent(renderer)
        assert box.x0 > 0 and box.x1 < W-18 and box.y0 > 0 and box.y1 < H, obj.get_text()
        assert not any(box.overlaps(old) for old in boxes), obj.get_text()
        boxes.append(box)
    OUT.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(OUT, dpi=175, facecolor="white")
    plt.close(fig)
    with Image.open(OUT) as im:
        print(OUT.name, im.size, "已核对文字框", len(boxes))
        im.verify()


if __name__ == "__main__":
    main()
