"""任务 13 共用画布，沿用任务 12 的色板。坐标以左上角为原点。"""
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
TAB, FIG = ROOT / "results/tables", ROOT / "results/figures"
INK, LABEL, LINE = "#142E42", "#425E70", "#C8D8DC"
JADE, RED, LIGHT, VIOLET = "#006F6A", "#AC4228", "#F0F6F6", "#554688"
FONTS = Path(os.getenv("TASK13_FONTS", "C:/Windows/Fonts" if os.name == "nt" else "/mnt/c/Windows/Fonts"))


class Canvas:
    """统一字号、色彩和图注。保存之前检查文字是否越界或互相遮挡。"""
    def __init__(self, h=900):
        self.h = h
        self.fig = plt.figure(figsize=(16, h/100), dpi=200, facecolor="white")
        self.ax = self.fig.add_axes([0, 0, 1, 1], xlim=(0, 1600), ylim=(h, 0))
        self.ax.axis("off")
        self.fonts = [FontProperties(fname=FONTS / f) for f in ("msyh.ttc", "msyhbd.ttc")]
        self.labels = []

    def text(self, x, y, s, size=20, color=INK, bold=False, align="left"):
        t = self.ax.text(x, y, s, ha=align, va="center", fontproperties=self.fonts[int(bold)],
                         fontsize=size*.72, color=color, zorder=8)
        self.labels.append(t)

    def box(self, x, y, w, h, color=LIGHT):
        self.ax.add_patch(Rectangle((x, y), w, h, facecolor=color, edgecolor="none", zorder=0))

    def line(self, x, y, u, v, color=LINE, lw=1.4, **kw):
        self.ax.plot((x, u), (y, v), color=color, linewidth=lw*.72, **kw)

    def dot(self, x, y, r, color, **kw):
        self.ax.add_patch(Circle((x,y), r, facecolor=color, **kw))

    def arrow(self, a, b, color, lw=2.6, style="-", **kw):
        self.ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=14,
                          linewidth=lw*.72, linestyle=style, color=color, **kw))

    def title(self, tag, title, subtitle):
        self.box(56, 37, 8, 69, JADE)
        self.text(86, 52, title, 35, INK, True)
        self.text(86, 96, subtitle, 20, LABEL)
        self.text(1544, 52, tag, 22, JADE, True, "right")
        self.line(56, 130, 1544, 130)

    def save(self, name, vector=False):
        self.fig.canvas.draw()
        r = self.fig.canvas.get_renderer()
        boxes = []
        for label in self.labels:
            b = label.get_window_extent(r)
            assert b.x0 >= 0 and b.x1 <= r.width and b.y0 >= 0 and b.y1 <= r.height, label.get_text()
            for prev, other in boxes:
                assert not b.overlaps(prev), (other, label.get_text())
            boxes.append((b, label.get_text()))
        path = FIG / f"13_{name}.png"
        self.fig.savefig(path, dpi=200, metadata={"Software": "Matplotlib"})
        with Image.open(path) as image:
            assert image.size == (3200, 2*self.h)
            print(path.name, image.size, "文字边界检查通过", len(boxes), "项")
        if vector:
            # 固定图元 ID，中文转为路径，便于无中文字体的设备查看。
            with matplotlib.rc_context({"svg.hashsalt": "task13", "svg.fonttype": "path"}):
                self.fig.savefig(path.with_suffix(".svg"), metadata={"Date": None})
        plt.close(self.fig)
