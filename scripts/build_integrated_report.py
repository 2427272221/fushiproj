"""从中文 Markdown 与已定版的表生成报告。图表直接画进 PDF，并导出同版 PNG。"""
import argparse
import os
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from PIL import Image
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from validate_integrated_report import ROOT, REPORT, TNK, rows, focus_rows, validate

INK, LABEL, LINE = "#142E42", "#425E70", "#C8D8DC"
JADE, RED, GREY, LIGHT = "#006F6A", "#AC4228", "#718897", "#F0F6F6"
W, H = A4
M = 42
WIDTH = W - 2*M
FIG = ROOT / "results/figures"
PDF = ROOT / "output/pdf/12_integrated_report.pdf"
BRIEF = ROOT / "notes/12_defense_summary.md"
BRIEF_PDF = PDF.with_name("12_defense_summary.pdf")
SECTIONS = ["研究摘要","图谱与注释","患者配对","T/NK 亚群","CD8 状态","潜在通讯",
            "空间探索","组织定位","方法决策","结论分级","研究局限","复现说明"]
REPO = "https://github.com/2427272221/lung-immune-atlas/blob/main/"


def value(v, digits=2):
    return f"{float(v):+.{digits}f}".replace("-", "−")


class Surface:
    """同一套左上角坐标用于图和正文，尺寸以磅为单位。"""
    def __init__(self, c, x=0, y=0, height=H):
        self.c, self.x, self.top = c, x, height-y

    def line(self,x1,y1,x2,y2,color=LINE,width=.6):
        self.c.setStrokeColor(HexColor(color))
        self.c.setLineWidth(width)
        self.c.line(self.x+x1,self.top-y1,self.x+x2,self.top-y2)

    def box(self,x,y,w,h,color=LIGHT):
        self.c.setFillColor(HexColor(color))
        self.c.rect(self.x+x,self.top-y-h,w,h,fill=1,stroke=0)

    def dot(self,x,y,r,color):
        self.c.setFillColor(HexColor(color))
        self.c.circle(self.x+x,self.top-y,r,fill=1,stroke=0)

    def text(self,x,y,s,size=10,color=INK,font="R",align="l"):
        s = str(s)
        missing = set(ord(ch) for ch in s if ord(ch) not in pdfmetrics.getFont(font).face.charWidths)
        if missing:
            raise ValueError(f"字体缺字 {''.join(chr(ch) for ch in missing)}")
        self.c.setFillColor(HexColor(color))
        self.c.setFont(font,size)
        draw = {"r":self.c.drawRightString,"l":self.c.drawString,"c":self.c.drawCentredString}[align]
        draw(self.x+x,self.top-y,s)

    def heading(self,title):
        self.text(2,16,title,11.4,INK,"B")
        self.line(1,26,WIDTH-1,26,INK,.9)


def forest(g):
    data = rows("12_broad_effects.csv")
    data.sort(key=lambda r:-float(r["paired_median_pp"]))
    names = {"5":"肿瘤上皮（工作注释）","3":"NK/细胞毒 T 混合群","13":"跨谱系增殖状态","10+19":"间质细胞"}
    g.heading("16 类细胞的配对比例差与 CLR 检验")
    g.text(WIDTH-2,16,"肿瘤减远端正常肺   /   10 对",9,LABEL,align="r")
    sx = lambda v: 124+(float(v)+30)*4.04
    for i,r in enumerate(data):
        if i%2==0:
            g.box(0,51+i*16.8,WIDTH,16.8,"#F5F8F9")
    for k in range(-30,21,10):
        g.line(sx(k),50,sx(k),319,LABEL if not k else LINE,.7 if not k else .4)
        g.text(sx(k),43,str(k).replace("-","−"),8.3,LABEL,align="c")
    for x,s in [(3,"大类"),(405,"差值（百分点）"),(463,"ΔCLR"),(507,"BH q")]:
        g.text(x,43,s,8.6,LABEL,"B","l" if x==3 else "r")
    for i,r in enumerate(data):
        y = 59+i*16.8
        v = float(r["paired_median_pp"])
        hit = r["robust_primary"]=="True"
        color = (RED if v>0 else JADE) if hit else GREY
        font = "B" if hit else "R"
        g.text(3,y+3.3,names.get(r["clusters"],r["cell_type"]),9,INK if hit else LABEL,font)
        g.line(sx(r["ci_low_pp"]),y,sx(r["ci_high_pp"]),y,color,1.45 if hit else .85)
        g.dot(sx(v),y,3 if hit else 2.15,color)
        for x,s in [(405,value(v)),(463,value(r["clr_effect"])),(507,f"{float(r['q_bh']):.5f}")]:
            g.text(x,y+3.3,s,9.1,color if hit else LABEL,font,"r")
    g.line(0,322,WIDTH,322)


def tnk(g):
    data = {r["cluster"]:r for r in rows("08_paired_clr_excluding_7.csv") if r["resolution_key"]==TNK}
    g.heading("T/NK 子集内的比例中位数与配对方向")
    for x,txt,c in [(374,"正常",JADE),(449,"肿瘤",RED)]:
        g.dot(x,12,3.6,c)
        g.text(x+9,15,txt,9.3,c,"B")
    scale = lambda v: 121 + v*5.98
    for t in [0,5,10,15,20]:
        g.text(scale(t),46,str(t)+"%",8.5,LABEL,align="c")
        g.line(scale(t),54,scale(t),230,LINE,.5)
    g.text(2,46,"亚簇",9,LABEL,"B")
    for x,s in [(296,"正常"),(343,"肿瘤"),(399,"ΔCLR"),(451,"同向"),(507,"BH q")]:
        g.text(x,46,s,8.8,LABEL,"B","r")
    for i,(k,label) in enumerate([("1","CD56dim NK"),("7","细胞毒 NK"),("4","细胞毒 T"),
                                   ("8","Treg"),("5","Trm 样 CD8 T"),("10","先天淋巴细胞样")]):
        r = data[k]
        a,b,d = [float(r[j]) for j in ("normal_median_pct","tumor_median_pct","median_delta_clr_tumor_minus_normal")]
        n = int(r["n_pairs_positive_clr"])
        y = 68+i*29.6
        g.text(2,y+3.4,k.zfill(2),9,LABEL)
        g.text(21,y+3.4,label,9.4,INK,"B")
        g.line(scale(a),y-1.8,scale(b),y+1.8,GREY,1.1)
        g.dot(scale(a),y-1.8,3.1,JADE)
        g.dot(scale(b),y+1.8,3.1,RED)
        for x,s,c in [(296,f"{a:.2f}%",JADE),(343,f"{b:.2f}%",RED),(399,value(d),INK),
                      (451,f"{n if d>0 else 10-n}/10",INK),(507,f"{float(r['q_bh']):.5f}",INK)]:
            g.text(x,y+3.4,s,9.0,c,"R","r")
        g.line(0,y+14,WIDTH,y+14)


def trends(g):
    a,b = rows("09_marker_trends.csv"),rows("09_marker_trends_sample_balanced.csv")
    corr = {r["gene"]:float(r["main_rho"]) for r in rows("09_marker_sensitivity.csv")}
    g.heading("细胞毒、驻留与耗竭相关标记的表达趋势")
    g.text(WIDTH-3,16,"横轴为 DPT   /   20 个等频箱",9,LABEL,align="r")
    for i,gene in enumerate(["GZMK","GZMB","ZNF683","ITGA1","LAG3","PDCD1","HAVCR2","TOX"]):
        # 最右一列的 0.7 刻度居中绘制，两侧为数字留白，避免导出 PNG 时裁边。
        x,y = (i%4)*127.2,46+(i//4)*113
        c = [JADE,JADE,RED,RED,LABEL,LABEL,LABEL,LABEL][i]
        g.text(x+2,y,gene,10,INK,"B")
        g.text(x+120,y,"ρ "+value(corr[gene],3),8.7,c,align="r")
        peak = max(float(r[gene]) for r in a+b)
        cap = (int(peak*10)+1)/10
        g.text(x+19,y+18,f"{cap:.1f}",7.3,LABEL,align="r")
        g.text(x+19,y+82,"0",7.3,LABEL,align="r")
        for dy in [15,47,79]:
            g.line(x+23,y+dy,x+120,y+dy,LINE,.6)
        for t in [0,.35,.7]:
            g.text(x+23+t/.7*97,y+91,f"{t:g}",7.7,LABEL,align="c")
        for table in [a,b]:
            g.c.setDash([] if table is a else [3,2])
            pts = [(x+23+float(r["dpt"])/.7*97,y+79-float(r[gene])/cap*64) for r in table]
            for p,q in zip(pts,pts[1:]):
                g.line(*p,*q,c if table is a else GREY,1.6 if table is a else 1.1)
        g.c.setDash([])


def communication(g):
    g.heading("五组信号的六项配对表达差")
    g.text(WIDTH-2,16,"条长表示表达分数差   /   同一刻度",9,LABEL,align="r")
    g.text(3,48,"配体与受体",9,LABEL,"B")
    g.text(157,48,"接收群体",9,LABEL,"B")
    for x,s in [(366,"Δ"),(424,"上升对数"),(506,"达标样本池")]:
        g.text(x,48,s,9,LABEL,"B","r")
    for i,r in enumerate(focus_rows()):
        y = 70+i*29
        v = float(r["paired_delta"])
        target = {"Treg":"Treg","CD8_T":"CD8 T","Endothelial":"内皮","NK_T_mixed":"NK 混合群"}[r["target"]]
        g.line(0,y-14,WIDTH,y-14)
        g.text(3,y+3,r["ligand"]+" – "+r["receptor"].replace("_","/"),9.1,INK,"B")
        g.text(157,y+3,target,9.3)
        g.box(224,y-3,93,6)
        g.box(224,y-3,93*v/.2,6,JADE if i!=5 else GREY)
        for x,s in [(366,value(v,4)),(424,r["pairs_up"]+"/"+r["n_pairs"]),(506,"两组" if r["arm_coverage"]=="both" else "仅肿瘤")]:
            g.text(x,y+3,s,9.3,INK,align="r")
    g.line(0,230,WIDTH,230)


def spatial(g):
    marks = {r["gene"]:float(r["per10k_spearman"]) for r in rows("11_heldout_markers.csv")}
    depth = {r["focal"]:r for r in rows("11_depth_sensitivity.csv") if r["stage"]=="full" and r["scale"]=="neighbor"}
    g.heading("留出基因预测   /   Spearman ρ")
    g.text(278,16,"与上皮邻域的相关   /   Spearman ρ",11.4,INK,"B")
    g.line(259,39,259,236,LINE)
    for i,gene in enumerate(["KRT19","EPCAM","MARCO","CD79A","MS4A1","FOXP3","GNLY","KLRD1"]):
        v,y = marks[gene],47+i*25
        g.text(2,y+3,gene,9.5,INK,"B")
        g.box(77+min(0,v*205),y-3.5,abs(v)*205,7,JADE if v>=0 else RED)
        g.text(244,y+3,value(v,3),9.5,INK,align="r")
    g.line(77,35,77,233,LABEL)
    for i,(k,name) in enumerate([("Treg","Treg"),("NK_T_mixed","NK/细胞毒 T 混合群")]):
        y = 52+i*105
        g.text(278,y,name,10.9,INK,"B")
        for j,(label,field) in enumerate([("原始","spearman"),("校正后","partial_spearman")]):
            v = float(depth[k][field])
            yy = y+25+j*24
            g.text(278,yy+3,label,9.4,LABEL)
            g.line(346,yy,346+v*250,yy,GREY if j==0 else JADE,1.6)
            g.dot(346+v*250,yy,3.7,GREY if j==0 else JADE)
            g.text(508,yy+3,value(v,3),9.5,INK,"B" if j else "R","r")
        g.line(346,y+15,346,y+59,LABEL)
    g.line(278,128,WIDTH,128)
    g.line(0,239,WIDTH,239)


CHARTS = {"12_paired_effects":(forest,326),"12_tnk_effects":(tnk,235),
          "12_cd8_trends":(trends,255),"12_ligand_receptor":(communication,235),
          "12_spatial_evidence":(spatial,244)}


def export_charts(poppler,work):
    # 仅转换这五幅新图，保留所有早期产物。
    for name,(draw,height) in CHARTS.items():
        path = work / (name+".pdf")
        c = Canvas(str(path),pagesize=(WIDTH,height),invariant=1)
        draw(Surface(c,height=height))
        c.showPage()
        c.save()
        subprocess.run([poppler,"-singlefile","-png","-r","240",str(path),str(work/name)],check=True)


def measure(s,font,size):
    return pdfmetrics.stringWidth(s,font,size)


def wrap(s,width,font,size):
    # 标点跟随前文，数字、百分号和命令行选项一同换行，尽量避免末行只余一两个字。
    pattern = r"[（“(]*(?:--[a-z]+|[+−]?[0-9]+(?:[.,/][0-9]+)*%?|[A-Za-z0-9_]+(?:[-/.][A-Za-z0-9_]+)*|.)[，。、）？！：%”！)\]]*"
    lines, line, w = [], [], 0
    for token in re.findall(pattern,s):
        tw = measure(token,font,size)
        if line and w+tw>width:
            lines.append(line)
            line,w = [],0
        if line or token.strip():
            line.append(token)
            w += tw
    if line:
        lines.append(line)
    if len(lines)>1:
        last,prev = lines[-1],lines[-2]
        while len(prev)>1 and measure("".join(last),font,size)<min(width*.36,size*10):
            if measure(prev[-1]+"".join(last),font,size)>width:
                break
            last.insert(0,prev.pop())
    for tokens in lines:
        out = "".join(tokens).strip()
        if out:
            if measure(out,font,size)>width+.01:
                raise ValueError(f"文字超出列宽 {out}")
            yield out


def links(s):
    return re.sub(r"\[([^\]]+)\]\([^)]+\)",r"\1",s)


def link_url(path):
    if path.startswith("https://"):
        return path
    return REPO + (REPORT.parent/path).resolve().relative_to(ROOT).as_posix()


def footer(g,page,source):
    g.line(0,775,WIDTH,775,LINE)
    label = links(source)
    fs = min(8.5,8.5*WIDTH/measure(label,"R",8.5))
    g.text(0,793,label,fs,LABEL)
    for link in re.finditer(r"\[([^\]]+)\]\(([^)]+)\)",source):
        x = M+measure(links(source[:link.start()]),"R",fs)
        g.c.linkURL(link_url(link[2]),(x,H-795,x+measure(link[1],"R",fs),H-782),relative=0,thickness=0)
    g.text(0,815,"GSE131907    /    肺腺癌单细胞与肺鳞癌空间切片研究",8.4,LABEL)
    g.text(WIDTH,815,f"{page:02d}   /   {len(SECTIONS):02d}" if page else "01   /   01",9,JADE,"B","r")


def draw_table(g,page,block,y,size,pad,paint):
    # Markdown 表格同时供 GitHub 和 PDF 使用，各行高度由最长单元格决定。
    cols = {9: (0,112,252,WIDTH), 10: (0,90,227,WIDTH), 12: (0,55,283,WIDTH)}[page]
    data = [[s.strip() for s in row.strip("|").split("|")] for row in block.splitlines()]
    groups = {"稳健结论":JADE, "边缘结果":RED, "阴性结果":LABEL, "探索性观察":"#4C5990"}
    fs = size-.85
    step = 1.38*fs
    margin = 4 + pad*.45
    for i,row in enumerate(data[:1]+data[2:]):
        if len(row)!=3:
            raise ValueError(f"第 {page} 页表格列数错误")
        cells = []
        for j,cell in enumerate(row):
            font = "B" if i==0 or j==0 else "R"
            lines = list(wrap(links(cell),cols[j+1]-cols[j]-16,font,fs))
            cells.append((font,lines))
        h = step*max(len(lines) for _,lines in cells)+2*margin
        if paint:
            g.box(0,y,WIDTH,h,INK if not i else ("#F2F7F8" if i%2 else "#FFFFFF"))
            if page==10 and i:
                g.box(0,y,2.4,h,groups[row[0]])
            for j,(font,lines) in enumerate(cells):
                color = "#FFFFFF" if i==0 else (groups.get(row[0],JADE) if j==0 else INK)
                cy = y+(h-step*len(lines))/2+fs
                for line in lines:
                    g.text(cols[j]+8,cy,line,fs,color,font)
                    cy += step
                if row[j].startswith("["):
                    url = link_url(re.search(r"\]\(([^)]+)\)",row[j])[1])
                    g.c.linkURL(url,(M+cols[j],H-y-h,M+cols[j+1],H-y),thickness=0)
            g.line(0,y+h,WIDTH,y+h,LINE,.35)
        y += h
    return y+pad


def draw_page(c,page,section):
    blocks = section.strip().split("\n\n")
    title = blocks.pop(0).lstrip("# ")
    source = blocks.pop().removeprefix("> ")
    c.bookmarkPage(str(page))
    c.addOutlineEntry(title,str(page))
    g = Surface(c,M)
    g.box(0,32,24,3.7,RED)
    g.text(32,37,"单细胞与空间转录组    /    整合报告",9,JADE,"B")
    g.text(WIDTH,37,f"{page:02d}     {SECTIONS[page-1]}",9.2,JADE,"B","r")
    if page>1:
        c.linkRect("", "1", (M,H-48,W-M,H-23), relative=0, thickness=0)
    g.line(0,49,WIDTH,49)
    fs = min(24 if page==1 else 20.6, WIDTH/measure(title,"B",1))
    g.text(0,86,title,fs,INK,"B")
    footer(g,page,source)

    # 垂直间距随段落数自适应，标题与随后的段落保持在同页。
    def body(size, pad, paint=False):
        y = 99
        for index,b in enumerate(blocks):
            if b.startswith("### "):
                y += 13+pad
                if paint:
                    g.text(0,y,b[4:],size+2.1,JADE,"B")
                y += 4
            elif b.startswith("|"):
                y = draw_table(g,page,b,y,size,pad,paint)
            elif b.startswith("- "):
                step = 23+pad
                for row in b.splitlines():
                    p,label,question = row[2:].split("　")
                    if paint:
                        g.line(0,y+5,WIDTH,y+5)
                        g.text(5,y+step*.55+6,p,10,RED,"B")
                        g.text(41,y+step*.55+6,label,size,INK,"B")
                        g.text(152,y+step*.55+6,question,size,LABEL)
                        g.text(WIDTH-7,y+step*.55+6,"→",11,JADE,"B","r")
                        c.linkRect("",str(int(p)),(M,H-y-5-step,M+WIDTH,H-y-5),relative=0,thickness=0)
                    y += step
            elif b.startswith("!["):
                path = (REPORT.parent/re.search(r"\]\(([^)]+)\)",b)[1]).resolve()
                y += 3+pad
                if path.stem in CHARTS:
                    draw,h = CHARTS[path.stem]
                    if paint:
                        draw(Surface(c,M,y))
                else:
                    with Image.open(path) as im:
                        w = WIDTH if page!=8 else 478
                        h = im.height*w/im.width
                    if paint:
                        c.drawImage(str(path),M+(WIDTH-w)/2,H-y-h,w,h)
                y += h+2
            else:
                caption = b.startswith(("*图","*表"))
                font = "B" if index==0 and page==1 else "R"
                fsize = size-1.45 if caption else size+(.4 if index==0 else 0)
                color = LABEL if caption else INK
                indent = 12 if index==0 else 0
                start = y
                for line in wrap(links(b).replace("**","").strip("*"),WIDTH-indent,font,fsize):
                    y += fsize*(1.47 if caption else 1.56)
                    if paint:
                        g.text(indent,y,line,fsize,color,font)
                if paint and indent:
                    g.box(0,start+5,2.4,y-start-3,RED)
                y += 3+pad
        return y

    size = 11.2
    while body(size,1)>763 and size>9.6:
        size -= .1
    if body(size,1)>763:
        raise ValueError(f"第 {page} 页正文过长，需重新排版")
    pad = min(13,(763-body(size,0))/(body(size,1)-body(size,0)))
    end = body(size,pad,True)
    print(f"第 {page} 页  正文 {size:.1f} pt  底线 {end:.1f} / 775")
    c.showPage()


def draw_brief(c,text):
    """答辩页与长报告共用字体、对照方向与数据来源。"""
    title,*entries = re.split(r"\n## ",text.strip())
    title = title.strip().removeprefix("# ")
    assert [e.splitlines()[0] for e in entries]==["研究问题","数据","方法","核心结论","证据边界"]
    entries[-1],source = entries[-1].rsplit("\n\n> ",1)
    c.setTitle(title+" | 答辩摘要")
    c.setAuthor("GSE131907 公开数据再分析")
    c.bookmarkPage("summary")
    c.addOutlineEntry(title,"summary")
    g = Surface(c,M)
    g.box(0,32,24,3.7,RED)
    g.text(32,37,"单细胞与空间转录组    /    答辩摘要",9,JADE,"B")
    g.text(WIDTH,37,"GSE131907     /     10 对手术样本",9.2,JADE,"B","r")
    g.line(0,49,WIDTH,49)
    g.text(0,86,title,24,INK,"B")
    footer(g,0,source.strip())

    def layout(fs,pad,paint=False):
        y = 102
        for index,entry in enumerate(entries,1):
            label,content = entry.strip().split("\n",1)
            if paint:
                g.line(0,y,WIDTH,y,JADE if index==4 else LINE)
                g.text(0,y+20,f"{index:02d}",9.6,RED,"B")
                g.text(0,y+38,label,12,JADE,"B")
            y += 6
            for block in content.strip().split("\n\n"):
                for item in block.splitlines():
                    special = item.startswith("- ")
                    font = "B" if index==1 or block.startswith("**") else "R"
                    ink = INK
                    x = 79
                    if special:
                        tag,item = item[2:].split("　")
                        ink = RED if tag=="升高" else JADE
                        if paint:
                            g.text(x,y+1.55*fs,tag,fs,ink,"B")
                        x += 32
                    for line in wrap(item.replace("**",""),WIDTH-x,font,fs):
                        y += 1.55*fs
                        if paint:
                            g.text(x,y,line,fs,ink,font)
                y += 5
            y += pad
        return y

    size = 11.8
    while layout(size,8)>765 and size>10:
        size -= .1
    pad = (765-layout(size,0))/5
    if pad<6:
        raise ValueError("答辩页正文过长")
    end = layout(size,pad,True)
    print(f"答辩页  正文 {size:.1f} pt  底线 {end:.1f} / 775")
    c.showPage()


def check_sources(text,brief):
    for path in re.findall(r"\]\((?!https:)([^)]+)\)",text+"\n"+brief):
        target = (REPORT.parent/path).resolve()
        if target.stem not in CHARTS and target != PDF and not target.is_file():
            raise FileNotFoundError(path)
    # 每张图表都有正文引用和图注或表题。只统计独立编号，防止把“全图 1”误作引用。
    for kind,count in (("图",7),("表",3)):
        labels = [str(i) for i in range(1,count+1)]
        if (re.findall(rf"^\*{kind} (\d+)　",text,re.M)!=labels
                or re.findall(rf"(?<![\u4e00-\u9fff*]){kind} (\d+)",text)!=labels):
            raise ValueError(f"{kind}题与正文引用不一致")
    print("来源链接与编号  7 幅图、3 张表均有对应正文引用")


def build():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fonts",type=Path,default=Path("C:/Windows/Fonts" if os.name=="nt" else "/mnt/c/Windows/Fonts"))
    parser.add_argument("--poppler",default="pdftoppm")
    parser.add_argument("--public", action="store_true", help="仅从公开汇总核验和制图")
    args = parser.parse_args()
    validate(public=args.public)
    for font,filename in [("R","msyh.ttc"),("B","msyhbd.ttc")]:
        pdfmetrics.registerFont(TTFont(font,str(args.fonts/filename),subfontIndex=0))
    text = REPORT.read_text(encoding="utf-8")
    brief = BRIEF.read_text(encoding="utf-8")
    check_sources(text,brief)
    sections = re.split(r"\n(?=## )",text)
    assert len(sections)==len(SECTIONS)
    PDF.parent.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=PDF.parent) as tmp:
        work = Path(tmp)
        c = Canvas(str(work/PDF.name),pagesize=A4,invariant=1,pageCompression=1)
        c.setTitle(sections[0].splitlines()[0][2:])
        c.setAuthor("GSE131907 公开数据再分析")
        for page,section in enumerate(sections,1):
            draw_page(c,page,section)
        c.save()
        c = Canvas(str(work/BRIEF_PDF.name),pagesize=A4,invariant=1,pageCompression=1)
        draw_brief(c,brief)
        c.save()
        export_charts(args.poppler,work)
        for name in CHARTS:
            (work/(name+".png")).replace(FIG/(name+".png"))
        (work/PDF.name).replace(PDF)
        (work/BRIEF_PDF.name).replace(BRIEF_PDF)
    print(f"{PDF}  {PDF.stat().st_size:,} 字节  5 幅汇总图")
    print(f"{BRIEF_PDF}  {BRIEF_PDF.stat().st_size:,} 字节  1 页")


if __name__ == "__main__":
    build()
