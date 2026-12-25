"""任务 13C。直接读已核对的汇总表绘制机制假说图，不依赖原始矩阵或患者明细。"""
import argparse

import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse, Polygon

from task13_plot import Canvas, FIG, INK, JADE, LABEL, LIGHT, LINE, RED, TAB, VIOLET


def evidence():
    """按键提取全图、T/NK 内和通讯效应，阻止用同名但不同分母的结果替代。"""
    atlas = pd.read_csv(TAB / "12_broad_effects.csv", dtype={"clusters": str}).set_index("clusters")
    sub = pd.read_csv(TAB / "08_paired_clr_excluding_7.csv")
    sub = sub[sub.resolution_key == "leiden_tnk_uncorrected_r0p8"].set_index("cluster")
    assert len(atlas) == 16 and len(sub) == 12 and (sub.n_pairs == 10).all()
    assert atlas.index.is_unique and sub.index.is_unique
    broad = atlas.loc[["18","5","2+4+16","9","1","3","7+15"]]
    assert broad.robust_primary.tolist() == [True,True,True,True,False,True,True]
    tnk = sub.loc[[1,7,4,8]]
    assert tnk.n_pairs_positive_clr.tolist() == [0,0,0,10]
    np.testing.assert_allclose(tnk.q_bh, .005859375)
    focus = pd.read_csv(TAB / "10_focus.csv").set_index(["source","target","ligand","receptor"])
    signals = focus.loc[[("Macrophage","Treg","IL10","IL10RA_IL10RB"),
                         ("Macrophage","CD8_T","CXCL10","CXCR3"),
                         ("Tumor_epi","NK_T_mixed","HLA-E","KLRC1_KLRD1")]]
    assert len(signals) == 3 and signals.n_pairs.tolist() == [10,10,7]
    assert signals.pairs_up.tolist() == [10,9,6] and signals.tumor_status.eq("called").all()
    receptors = pd.read_csv(TAB / "10_complex_detection.csv").set_index(["group","kind","complex"])
    il10 = receptors.loc[("all","Treg","IL10RA_IL10RB")]
    assert (il10.co_detected, il10.cells) == (140,3382)
    cx = pd.read_csv(TAB / "13_cxcl13_summary.csv").iloc[0]
    tls = pd.read_csv(TAB / "13_tls_context.csv").set_index(["stage","side"]).loc[("validation","in")]
    assert (cx.n_cells, cx.CXCL13_n, cx.CD4_and_CXCL13_n) == (810,370,111)
    assert (tls.n, tls.b_and_cd3d_and_cxcl13) == (142,14)
    print("全图 ΔCLR 与 BH q\n", broad[["cell_type","clr_effect","q_bh"]].to_string())
    print("T/NK 内 ΔCLR 与 BH q\n", tnk[["median_delta_clr_tumor_minus_normal","q_bh"]].to_string())
    print("候选配体–受体分数中位差\n", signals[["paired_delta","pairs_up","n_pairs"]].to_string())
    print("Treg 双受体共检", il10.co_detected, "/", il10.cells, "CXCL13 检出", int(cx.CXCL13_n),
          "/", int(cx.n_cells), "空间三者共检", int(tls.b_and_cd3d_and_cxcl13), "/", int(tls.n))
    return broad, tnk, signals, il10, cx, tls


def cell(c, x, y, kind):
    """以矢量图元区分上皮、髓系、淋巴细胞，图形大小不编码细胞数。"""
    def oval(a,b,w,h,angle,fill,edge="none",lw=1.3):
        c.ax.add_patch(Ellipse((x+a,y+b),w,h,angle=angle,facecolor=fill,
                              edgecolor=edge,linewidth=lw,zorder=3))
    def shape(a,b,r,n,fill,edge,phase=0,ruffle=False):
        t = np.arange(n)*2*np.pi/n + phase
        radius = r*(1+.12*np.cos(8*t)+.055*np.sin(13*t)+.06*np.cos(5*t)) if ruffle else r
        pts = np.c_[x+a+radius*np.cos(t), y+b+radius*np.sin(t)]
        c.ax.add_patch(Polygon(pts,closed=True,facecolor=fill,edgecolor=edge,lw=1.25,
                              joinstyle="round",zorder=3))
    if kind == "alveolus":
        for a,b,angle in [(-29,-17,25),(26,-19,-25),(0,29,0)]:
            oval(a,b,62,58,angle,"#E4F3F0",JADE,2)
            oval(a,b,49,46,angle,"white")
        for a,b,angle in [(-47,-38,-42),(47,-38,42),(-22,45,55),(20,47,-45),(0,-22,90)]:
            oval(a,b,19,6,angle,JADE)
    elif kind == "tumor":
        for i,(a,b) in enumerate([(-31,-20),(3,-36),(35,-14),(-34,18),(31,24),(0,37),(0,0)]):
            shape(a,b,23,6,"#F9D9C9" if i%2 else "#F6C9B6",RED,.23+i*.25)
            oval(a-1,b+2,22,17,i*44,RED)
            oval(a-2,b,7,5,0,"#F4B194")
    elif kind == "mac":
        shape(0,0,58,180,"#CEE3EA","#305B73",ruffle=True)
        oval(-8,0,66,48,-40,"#305B73")
        oval(7,12,46,36,-42,"#CEE3EA")
        for a,b,r in [(30,-21,7),(21,22,9),(-20,-34,6),(-34,26,6),(5,37,5),(36,1,4)]:
            oval(a,b,r*2,r*2,0,"#9BBECC","#5B879C",.7)
    elif kind == "b":
        for a,b in [(-33,10),(-16,-28),(24,-30),(40,10),(4,34),(2,-2)]:
            oval(a,b,42,42,0,"#FBE4D8",RED)
            oval(a-3,b,27,29,0,"#B85238")
            oval(a+6,b-6,5,5,0,"#FDD9B9")
    else:
        rim, body = (RED,"#F9D9C9") if kind=="treg" else (JADE,"#DAEDE8")
        oval(0,0,85,85,0,body,rim,1.6)
        oval(-7,-4,57,54,30,rim)
        if kind == "treg":
            for t in np.arange(8)*np.pi/4:
                u,v = np.cos(t),np.sin(t)
                c.line(x+42*u,y+42*v,x+49*u,y+49*v,rim,2,zorder=4)
                oval(50*u,50*v,6,6,0,rim)
        else:
            for a,b in [(18,22),(28,8),(6,30),(-7,30),(24,-17),(31,-5)]:
                oval(a,b,7,7,0,VIOLET)
            if kind == "mixed":
                oval(26,17,48,48,0,"#E0E7F4",VIOLET)
                oval(23,14,32,30,-32,VIOLET)


def draw(broad, tnk, signals, il10, cx, tls):
    c = Canvas(1080)
    c.title("13C   /   机制假说", "肺腺癌微环境的相对构成变化与候选信号",
            "GSE131907    /    10 对手术样本    /    肿瘤减远端正常肺    /    竖箭头标示 ΔCLR，虚线箭头标示配体到受体的候选方向")

    def effect(x,y,v,align="left",size=24):
        color = RED if v>0 else JADE
        number = f"{v:+.2f}".replace("-", "−")
        offset = 0 if align=="left" else -54
        c.arrow((x+offset,y+13*np.sign(v)), (x+offset,y-13*np.sign(v)), color, 3)
        c.text(x+offset+16,y,number,size,color,True)

    def signal(i, start, y):
        row = signals.iloc[i]
        _,_,ligand,receptor = row.name
        mid = (start+1050)/2
        c.arrow((start,y),(1050,y),VIOLET,2.5,(0,(4,3)))
        c.text(mid,y-27,ligand+" – "+receptor.replace("_","/"),21,VIOLET,True,"center")
        c.text(mid,y+26,f"ΔS {row.paired_delta:+.3f}    {row.pairs_up}/{row.n_pairs} 对上升",19,LABEL,False,"center")

    # 全图构成和通讯的接收端均用原始大类，避免把混合群通讯外推至子簇。
    a = broad.clr_effect
    c.line(435,162,435,402)
    c.text(61,177,"肺泡置换假说",25,INK,True)
    cell(c,126,277,"alveolus")
    c.text(218,249,"AT1 肺泡上皮",23,INK,True)
    effect(227,296,a["18"])
    c.text(62,372,"AT1 相对占比下降，置换过程待验证",19,LABEL)
    c.line(57,403,406,403)
    cell(c,125,488,"tumor")
    c.text(211,441,"肿瘤上皮扩张",24,INK,True)
    effect(220,487,a["5"])
    c.text(211,531,"工作注释",19,LABEL)
    c.text(570,177,"巨噬细胞枢纽",25,INK,True,"center")
    cell(c,570,282,"mac")
    effect(570,381,a["2+4+16"],"center")
    c.line(624,248,658,214,VIOLET,2.5,ls=(0,(4,3)))
    c.line(624,316,658,354,VIOLET,2.5,ls=(0,(4,3)))
    signal(0,658,214)
    signal(1,658,354)
    signal(2,436,488)
    cell(c,1119,214,"treg")
    c.text(1196,170,"Treg 刹车假说",24,INK,True)
    effect(1205,214,a["9"])
    c.text(1196,256,f"双受体共检 {il10.co_prop:.2%}，功能待证",19,LABEL)
    cell(c,1119,354,"cd8")
    c.text(1196,321,"CD8 细胞毒 T",24,INK,True)
    c.text(1196,362,f"ΔCLR {a['1']:.2f}    q = {broad.at['1','q_bh']:.3f}".replace("-","−"),21,LABEL,True)
    c.text(1196,398,"全图大类未见显著变化",19,LABEL)
    cell(c,1119,488,"mixed")
    c.text(1196,463,"NK / 细胞毒 T 混合簇",24,INK,True)
    effect(1205,511,a["3"])

    # 单列 T/NK 分母，避免把 CD8 大类与含 γδ T 成分的细胞毒亚簇等同。
    c.box(56,575,1488,125,LIGHT)
    c.text(80,613,"T/NK 子集内",23,INK,True)
    c.text(80,663,"四项均 10/10 对同向",18,LABEL)
    for x, label, k in [(468,"CD56dim NK",1),(740,"细胞毒 NK",7),
                        (1050,"细胞毒 T（含 γδ T 成分）",4),(1374,"Treg",8)]:
        c.text(x,613,label,21,INK,True,"center")
        effect(x,662,tnk.at[k,"median_delta_clr_tumor_minus_normal"],"center")
    for x in [322,604,875,1224]:
        c.line(x,598,x,676,LINE)

    # B 谱系、CXCL13 亚簇和独立肺鳞癌切片并列，不画跨队列的因果连线。
    cell(c,129,807,"b")
    c.text(214,769,"B 谱系反攻假说",24,INK,True)
    effect(223,814,a["7+15"])
    c.text(214,859,"全图相对占比上升",19,LABEL)
    c.line(471,749,471,880)
    c.text(519,768,"CD4 Tfh 样线索",24,INK,True)
    c.text(519,815,f"CXCL13 检出 {cx.CXCL13_n:.0f}/{cx.n_cells:.0f}，与 CD4 共检 {cx.CD4_and_CXCL13_n:.0f} 个",20,LABEL)
    c.text(519,858,"富集亚簇与 B 谱系 9/10 对同升，升幅负相关",19,LABEL)
    c.line(1013,749,1013,880)
    c.text(1057,768,"未成熟 TLS 候选",24,INK,True)
    c.text(1057,815,f"肺鳞癌单切片   /   三者同点 {tls.b_and_cd3d_and_cxcl13:.0f}/{tls.n:.0f}",20,LABEL)
    c.text(1057,858,"B 标记、CD3D 与 CXCL13 共存，分区未证实",19,LABEL)
    c.line(56,912,1544,912,INK,1.7)
    c.text(56,949,"ΔCLR 为患者内中心化对数比差的中位数。上图与 B 谱系参照全图 16 类，色带内参照 T/NK 的 12 个保留亚簇。",20,INK)
    c.text(56,994,"ΔS 为配体–受体表达分数的配对中位差，分数旁列上升对数 / 可用对数。未做通讯置换检验，箭头不代表因果或功能强度。",20,LABEL)
    c.text(56,1039,"细胞图形为示意，相对构成不能换算为绝对密度。空间结果仅供外部对照，不能用肺鳞癌切片验证肺腺癌中的互作。",20,LABEL)
    c.save("mechanism", vector=True)
    # Matplotlib 在路径坐标行末默认写空格。保留换行分隔，清理末尾空白。
    svg = FIG / "13_mechanism.svg"
    rows = svg.read_text(encoding="utf8").splitlines()
    svg.write_text("".join(line.rstrip()+"\n" for line in rows), encoding="utf8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true", help="仅核对数据源和图件结构")
    args = parser.parse_args()
    data = evidence()
    if not args.check_only:
        draw(*data)
    from xml.etree import ElementTree
    from PIL import Image
    svg = ElementTree.parse(FIG / "13_mechanism.svg")
    assert not svg.findall(".//{*}image") and len(svg.findall(".//{*}path")) > 100
    with Image.open(FIG / "13_mechanism.png") as image:
        assert image.size == (3200,2160)
        image.verify()
    print("机制图 PNG 完整，SVG 为纯矢量路径")
