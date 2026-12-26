"""任务 17。箱线和森林图只读汇总；KM 的事件日节点保留在本地。"""
from argparse import ArgumentParser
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

from task17_preflight import ROOT, LOCAL, TAB, GENES, OUTCOMES, SIG

warnings.filterwarnings("error", message="Glyph .* missing from font.*")
FONT = os.environ.get("FUSHI_CJK", "/mnt/c/Windows/Fonts/msyh.ttc")
BOLD = os.environ.get("FUSHI_CJK_BOLD", "/mnt/c/Windows/Fonts/msyhbd.ttc")
INK, GRAY, LINE = "#152F46", "#475F74", "#CFDCE3"
TEAL, BLUE, CLAY, PALE = "#006D65", "#35599A", "#AB471C", "#F2F6F8"
NAMES = dict(Treg="Treg", Cytotoxic="细胞毒淋巴", B_lineage="B 谱系", TMB="TMB")
W = 1600


def qfmt(q):
    if q >= .001:
        return f"{q:.4f}"
    a, b = f"{q:.2e}".split("e")
    # 微软雅黑不含上标负号，改用数学字形排印指数。
    return rf"${a} \times 10^{{{int(b)}}}$"


def num(v):
    return f"{v:.3f}".replace("-", "−")


class Page:
    def __init__(self, height, label, title, detail):
        self.height = height
        self.fig = plt.figure(figsize=(W/100, height/100), dpi=100, facecolor="white")
        self.ax = self.fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(height, 0))
        self.ax.axis("off")
        self.labels = []
        self.text(56, 42, "TCGA-LUAD     /     免疫微环境", 19, TEAL, True)
        self.text(1544, 42, label, 19, GRAY, ha="right")
        self.text(54, 98, title, 38, INK, True)
        self.text(56, 151, detail, 21, GRAY)
        self.line(56, 187, 1544, 187, INK, 1.2)

    def text(self, x, y, s, size=20, c=INK, bold=False, ha="left"):
        fp = FontProperties(fname=BOLD if bold else FONT, size=size*.72)
        self.labels.append(self.ax.text(x, y, str(s), fontproperties=fp, color=c, va="center", ha=ha, zorder=6))

    def line(self, x, y, x1, y1, c=LINE, lw=1, **kwargs):
        self.ax.plot([x, x1], [y, y1], color=c, lw=lw, **kwargs)

    def rect(self, x, y, w, h, fc, ec="none", lw=1):
        self.ax.add_patch(Rectangle((x, y), w, h, facecolor=fc, edgecolor=ec, lw=lw))

    def end(self, stem):
        # 在排版分辨率与导出分辨率各运行一次，检查文字交叠及画布越界。
        for dpi in (100, 175):
            self.fig.set_dpi(dpi)
            self.fig.canvas.draw()
            renderer = self.fig.canvas.get_renderer()
            boxes = []
            for obj in self.labels:
                b = obj.get_window_extent(renderer)
                s = dpi/100
                assert 32*s < b.x0 < b.x1 < (W-32)*s and 8*s < b.y0 < b.y1 < (self.height-8)*s, obj.get_text()
                for old, label in boxes:
                    assert not b.overlaps(old), (obj.get_text(), label)
                boxes.append((b, obj.get_text()))
        dest = ROOT / "results/figures" / f"17_{stem}.png"
        tmp = dest.with_suffix(".tmp.png")
        self.fig.savefig(tmp, dpi=175, facecolor="white")
        plt.close(self.fig)
        with Image.open(tmp) as im:
            print(dest.name, im.size, "双分辨率文字框校验", len(boxes))
            assert im.width == 2800
            im.verify()
        tmp.replace(dest)
        if LOCAL.is_dir():
            with Image.open(dest) as im:
                im.resize((1280, round(im.height*1280/im.width)), Image.Resampling.LANCZOS).save(LOCAL / dest.name)


def boxes():
    summ = pd.read_csv(TAB / "17_signature_summary.csv").set_index(["population", "signature"])
    tests = pd.read_csv(TAB / "17_tissue.csv").query("population == 'main'").set_index("signature")
    pairs = pd.read_csv(TAB / "17_paired.csv").set_index("signature")
    assert (tests.q_bh < .05).all() and tests.direction_match.all() and (pairs.q_bh < .05).all()
    p = Page(990, "任务 17A     组织对照",
             "肿瘤中 Treg 和 B 谱系签名较高，细胞毒淋巴签名较低",
             "509 份原发肿瘤与 59 份正常肺组织。每个基因以肿瘤主集为参照做 z 标准化，再取签名内标记的均值。")
    for x, value in [(58, "表达签名"), (233, "组织"), (350, "签名分数"), (1040, "中位数"), (1157, "Cliff’s δ"), (1283, "BH q"), (1440, "配对同向")]:
        p.text(x, 224, value, 19, GRAY, True)
    p.line(56, 253, 1544, 253)

    def axis(z):
        assert -3.15 < z < 2.6
        return 350+(z+3.15)*117

    for z in range(-3, 3):
        x = axis(z)
        p.line(x, 262, x, 753, "#8CA2B3" if z == 0 else "#E4EBEF", 1.1, ls="--" if z == 0 else "-")
        p.text(x, 788, str(z).replace("-", "−"), 19, GRAY, ha="center")
    for i, k in enumerate(SIG):
        y = 338 + 167*i
        p.text(58, y, NAMES[k], 24, INK, True)
        for dy, pop, name, color, bg in [(-32, "normal", "正常", BLUE, "#E2EBFB"), (32, "main", "肿瘤", TEAL, "#D4EEE8")]:
            row = summ.loc[pop, k]
            yp = y+dy
            p.text(233, yp, name, 20, color, True)
            lo, a, m, b, hi = map(axis, (row.whisker_low, row.q25, row["median"], row.q75, row.whisker_high))
            assert lo < a < m < b < hi and hi < 1030
            p.line(lo, yp, a, yp, color, 1.5)
            p.line(b, yp, hi, yp, color, 1.5)
            for j in [lo, hi]:
                p.line(j, yp-9, j, yp+9, color, 1.5)
            p.rect(a, yp-18, b-a, 36, bg, color, 1.4)
            p.line(m, yp-18, m, yp+18, color, 2.6)
            p.text(1040, yp, num(row["median"]), 20, color, True)
        test = tests.loc[k]
        p.text(1157, y, num(test.delta), 21, INK, True)
        p.text(1283, y, qfmt(test.q_bh), 19, INK)
        p.text(1440, y, f"{pairs.at[k,'concordant']} / {pairs.at[k,'pairs']}", 21, TEAL, True)
        p.line(56, y+83, 1544, y+83)
    p.line(56, 825, 1544, 825, INK)
    p.text(56, 863, "箱体为中间 50% 的分数，竖线为中位数，须延伸至 1.5 倍四分位距范围内的观测值。未展示离群点，检验保留全部样本。", 19, GRAY)
    p.text(56, 905, "δ 为肿瘤相对正常组织的秩效应。主比较用双侧 Mann–Whitney U，三项做 BH 校正。最右列为 58 对中符合单细胞预期的对数。", 19, GRAY)
    p.text(56, 947, "三项配对检验均通过 BH 校正。细胞毒淋巴签名包含 CD8 T 信号，无法单独推断 NK 的相对占比。", 20, TEAL, True)
    p.end("signature_boxes")


def forest():
    df = pd.read_csv(TAB / "17_associations.csv").set_index(["gene", "outcome"])
    assert len(df) == 20 and (df.q_bh < .05).sum() == 5
    assert set(df[df.q_bh.lt(.05)].index) == {("TP53", "TMB"), ("KEAP1", "Treg"), ("KEAP1", "TMB"),
                                             ("EGFR", "Cytotoxic"), ("EGFR", "TMB")}
    p = Page(1510, "任务 17B     突变关联",
             "20 项关联中有 5 项通过校正，其中 2 项涉及免疫签名",
             "509 例原发肿瘤。每个基因分别比较突变组与野生型组。δ < 0 表示突变组偏低，δ > 0 表示突变组偏高。")
    for x, s in [(56, "基因"), (239, "结局"), (411, "中位数"), (1127, "δ 及 95% 区间"), (1422, "BH q")]:
        p.text(x, 222, s, 19, GRAY, True)
    for x in (56, 411):
        p.text(x, 258, "突变 / 野生型", 17, GRAY)
    p.text(847, 222, "Cliff’s δ", 19, GRAY, True, "center")

    def axis(v):
        assert -.60 <= v <= .60
        return 847+408*v

    for j in [-.6, -.3, 0., .3, .6]:
        p.text(axis(j), 258, f"{j:.1f}".replace("-", "−") if j else "0", 18, GRAY, ha="center")
    for i, gene in enumerate(GENES):
        y0 = 285+208*i
        if i % 2 == 0:
            p.rect(55, y0, 1490, 208, PALE)
        p.line(55, y0, 1545, y0)
        first = df.loc[gene, "Treg"]
        p.text(68, y0+84, gene, 26, INK, True)
        p.text(68, y0+124, f"{first.n_first} / {first.n_second}", 20, GRAY)
        for tick in [-.6, -.3, 0, .3, .6]:
            p.line(axis(tick), y0, axis(tick), y0+208, "#8A9BA8" if tick == 0 else "#DBE4EA", 1.3 if tick == 0 else .7)
        for j, k in enumerate(OUTCOMES):
            row = df.loc[gene, k]
            y = y0+26+52*j
            sig = row.q_bh < .05
            color = (BLUE if row.delta < 0 else TEAL) if sig else GRAY
            p.text(239, y, NAMES[k], 20, color, sig)
            a, b = row.median_first, row.median_second
            p.text(411, y, f"{a:.2f} / {b:.2f}".replace("-", "−"), 19)
            lo, mid, hi = map(axis, (row.ci_low, row.delta, row.ci_high))
            p.line(lo, y, hi, y, color, 2.1 if sig else 1.3)
            for x in [lo, hi]:
                p.line(x, y-5, x, y+5, color, 1.3)
            p.ax.plot(mid, y, "o", ms=9, mew=1.65, mec=color, mfc=color if sig else "white", zorder=4)
            p.text(1127, y, f"{num(row.delta)}  [{num(row.ci_low)}, {num(row.ci_high)}]", 18, color, sig)
            p.text(1422, y, qfmt(row.q_bh), 18, color, sig)
    p.line(55, 1325, 1545, 1325, INK)
    p.text(56, 1365, "实心点为 20 项双侧 Mann–Whitney U 检验中 BH q < 0.05 的结果。线段为分组重抽 5,000 次的 95% 百分位区间，区间未作多重校正。", 19, GRAY)
    p.text(56, 1411, "签名中位数使用标记基因 z 分数的均值。TMB 为每 Mb 非沉默变异数，按 38 Mb 估算。未校正分期、吸烟史或共突变。", 19, GRAY)
    p.text(56, 1458, "KEAP1 突变组的 Treg 签名较低，EGFR 突变组的细胞毒淋巴签名较低。KRAS 三项签名均与预设方向相反，均未达显著。", 20, TEAL, True)
    p.end("mutation_forest")


def km():
    tests = pd.read_csv(TAB / "17_survival.csv").set_index("signature")
    annual = pd.read_csv(TAB / "17_km_years.csv").set_index(["signature", "group", "year"])
    assert tests.index[tests.q_bh < .05].tolist() == ["Treg", "B_lineage"]
    p = Page(1080, "任务 17C     总生存",
             "Treg 和 B 谱系签名高组的总生存曲线整体较高",
             "496 例有效随访，179 个死亡事件。各签名按中位数分组，每组 248 例。图示前 5 年，log-rank 检验使用全部有效随访。")
    groups = [("high", "高组", TEAL), ("low", "低组", CLAY)]
    for i, (code, label, color) in enumerate(groups):
        x = 607+211*i
        p.line(x, 229, x+50, 229, color, 2.7, ls="-" if code == "high" else "--")
        p.text(x+65, 229, "签名"+label, 20, color, True)
    p.text(56, 229, "总生存概率", 19, GRAY)
    p.text(1544, 229, "横轴为随访年数", 19, GRAY, ha="right")
    for i, k in enumerate(SIG):
        test = tests.loc[k]
        left = 125+502*i
        center = left+197
        p.text(center, 294, NAMES[k], 27, INK, True, "center")
        p.text(center, 338, f"log-rank p = {test.p:.4f}     BH q = {test.q_bh:.4f}",
               20, TEAL if test.q_bh < .05 else GRAY, test.q_bh < .05, "center")
        for val in range(0, 101, 25):
            yy = 730-val*3.4
            p.line(left, yy, left+394, yy, LINE)
            p.text(left-14, yy, f"{val}%", 17, GRAY, ha="right")
        for year in range(6):
            x = left+year*394/5
            p.text(x, 759, year, 18, GRAY, ha="center")
            p.line(x, 730, x, 736, GRAY)
        p.line(left, 390, left, 730, GRAY)
        p.line(left, 730, left+394, 730, GRAY)
        p.text(left-56, 812, "在险人数", 18, GRAY, True)
        for j, (code, label, color) in enumerate(groups):
            c = pd.read_csv(LOCAL / f"km_{k}_{code}.csv")
            assert c.deaths.sum() == test[f"events_{code}"] and c.risk.iloc[0] == test[f"n_{code}"]
            assert c.day.max() >= 5*365.25
            keep = c.day <= 5*365.25
            years = np.r_[0., c.day[keep]/365.25, 5.]
            sf = np.r_[1., c.survival[keep], c.survival[keep].iloc[-1]]
            p.ax.step(left+years*394/5, 730-340*sf, where="post", color=color,
                      lw=2.05, ls="-" if code == "high" else "--", zorder=4)
            y = 855+41*j
            p.text(left-56, y, label, 18, color, True)
            for year in range(6):
                point = annual.loc[(k, code, year)]
                np.testing.assert_allclose(point.survival, sf[np.searchsorted(years, year, side="right")-1])
                p.text(left+year*394/5, y, int(point.at_risk), 19, color, ha="center")
    p.line(55, 942, 1545, 942, INK)
    p.text(56, 987, "三项双侧 log-rank 检验统一做 BH 校正。细胞毒淋巴签名未达显著。曲线未标出个体删失点，删失已计入在险人数和生存估计。", 19, GRAY)
    p.text(56, 1032, "第 5 年每组仅 25 至 27 人仍在险。未调整分期、吸烟史或治疗，不能据此认定签名具有独立预后价值。", 20, CLAY, True)
    p.end("survival_km")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--public-only", action="store_true", help="只用汇总表重绘箱线图与森林图")
    args = parser.parse_args()
    boxes()
    forest()
    if not args.public_only:
        km()
