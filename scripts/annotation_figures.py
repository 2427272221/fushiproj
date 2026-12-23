"""任务 6 的报告图。所有分组来自人工注释，作者标签不参与作图。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager, patheffects
from matplotlib.colors import LinearSegmentedColormap, to_rgb

from cluster_figures import label_positions

INK, MUTED, RULE = '#152f46', '#52697c', '#d7e2ea'
COLORS = ['#276bb2', '#263780', '#bf5632', '#04a6aa', '#da8941', '#a43175', '#d4629e', '#6e49a9',
          '#9a361d', '#5398d5', '#639538', '#996120', '#e39d15', '#473f56', '#087755', '#aa85cf',
          '#ed715e', '#b050bb', '#cd3571', '#94ae30', '#a46c8c', '#08a989', '#b47b37'] + ['#647484'] * 3
SHORT = {1: 'CD8 细胞毒 T', 2: '肺泡巨噬细胞', 3: 'NK/细胞毒 T 混合簇', 4: '驻留/单核来源巨噬', 5: '肿瘤上皮*',
         6: '肺泡 II 型（AT2）', 9: '调节性 T（Treg）', 12: '树突状细胞（cDC2 为主）',
         13: '增殖细胞（状态）', 16: '巨噬（脂质/铁代谢）', 18: '肺泡 I 型（AT1）',
         20: 'Club/分泌上皮', 22: '浆细胞样树突状（pDC）'}


def setup_fonts():
    # 项目运行在 WSL，优先使用本机中文字体。
    font = Path('/mnt/c/Windows/Fonts/msyh.ttc')
    families = ['Microsoft YaHei', 'Noto Sans CJK SC', 'DejaVu Sans']
    if font.exists():
        font_manager.fontManager.addfont(font)
        bold = font.with_name('msyhbd.ttc')
        if bold.exists():
            font_manager.fontManager.addfont(bold)
        families[0] = font_manager.FontProperties(fname=font).get_name()
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': families,
                         'text.color': INK, 'xtick.color': INK, 'ytick.color': INK,
                         'axes.labelcolor': MUTED, 'axes.unicode_minus': False})


def draw_umap(xy, labels, ann, path):
    setup_fonts()
    fig = plt.figure(figsize=(17.4, 10), facecolor='white')
    fig.text(.037, .924, '肺腺癌与正常肺组织的单细胞图谱', size=24, weight='bold')
    fig.text(.038, .877, f'GSE131907     /     {len(labels):,} 个细胞     /     26 个样本     /     Harmony 30 PC     /     Leiden 0.8',
             size=12, color=MUTED)
    ax = fig.add_axes([.035, .118, .534, .716])
    order = np.random.default_rng(0).permutation(len(labels))
    codes = labels.to_numpy().astype(int)
    colors = np.array([to_rgb(c) for c in COLORS])[codes]
    ax.scatter(*xy[order].T, c=colors[order], s=1.85, alpha=.79, lw=0, rasterized=True)
    span = np.ptp(xy, axis=0).max()
    positions = label_positions(xy, labels, span)
    for k, pos in positions.items():
        if k >= 23:
            pts = xy[codes == k]
            ax.scatter(*pts.T, c=COLORS[k], s=6, lw=0)
        ax.text(*pos, str(k), color=INK, size=10, ha='center', va='center', weight='bold',
                path_effects=[patheffects.withStroke(linewidth=3.1, foreground='white')])
    ax.set_aspect('equal', adjustable='datalim')
    ax.set(xticks=[], yticks=[], xlabel='UMAP 1', ylabel='UMAP 2')
    ax.spines[['top', 'right']].set_visible(False)
    for side in ['left', 'bottom']:
        ax.spines[side].set_color(RULE)
    for start, x in [(0, .588), (12, .796)]:
        fig.text(x, .817, '簇号与人工注释', color=MUTED, size=10)
        fig.text(x+.182, .817, '细胞数', color=MUTED, ha='right', size=10)
        for j in range(12):
            k = start + j
            y = .768 - .052*j
            if k == 23:
                fig.text(x, y, '23–25   单样本小簇，待复核', size=9.2, color=MUTED, va='center')
                n = ann.loc[~ann.include_in_major_stats, 'n_cells'].sum()
            else:
                fig.text(x+.008, y, str(k), ha='center', va='center', color='white', size=9, weight='bold',
                         bbox=dict(facecolor=COLORS[k], edgecolor='none', boxstyle='circle,pad=0.32'))
                fig.text(x+.026, y, SHORT.get(k, ann.at[k, 'label']), size=10.4, va='center')
                n = ann.at[k, 'n_cells']
            fig.text(x+.182, y, f'{n:,}', ha='right', va='center', size=10.2, color=MUTED)
    fig.text(.037, .041, '* 簇 5 为工作注释，组织来源不能单独证明恶性。簇 13 表示增殖状态。灰色小簇保留在图中，不计入大类统计。',
             size=11, color=MUTED)
    fig.savefig(path, dpi=210, facecolor='white')
    plt.close(fig)


# 基因按注释排序。簇 3 与簇 1 共享细胞毒信号，同时展示 CD3D 以辨认边界。
DOT_GENES = {
    0: 'CD3D IL7R', 1: 'CD8A CCL5', 3: 'KLRD1 GNLY', 9: 'FOXP3 CTLA4',
    7: 'MS4A1 CD79A', 15: 'MZB1 DERL3', 2: 'MARCO FABP4', 4: 'C1QA FOLR2',
    16: 'FTL APOC1', 8: 'FCN1 S100A12', 12: 'CD1C CLEC10A', 22: 'LILRA4 CLEC4C',
    11: 'TPSAB1 CPA3', 5: 'EPCAM CEACAM6', 6: 'SFTPD ABCA3', 18: 'AGER CAV1',
    17: 'FOXJ1 TEKT1', 20: 'SCGB1A1 CYP2F1', 10: 'COL1A2 DCN', 19: 'MYH11 CNN1',
    14: 'VWF PECAM1', 21: 'PROX1 CCL21', 13: 'MKI67 TOP2A',
}


def draw_dotplot(adata, ann, path, tables):
    from annotation_markers import marker_evidence

    setup_fonts()
    order = list(DOT_GENES)
    genes = ' '.join(DOT_GENES.values()).split()
    assert sorted(order) == list(range(23)) and len(set(genes)) == 46
    df = marker_evidence(adata, adata.uns['rank_genes_groups'], genes)
    df = df.loc[df.cluster.isin(order), ['cluster', 'gene', 'detected_in_pct', 'mean_log1p_in']].copy()
    df['relative_expression'] = df.mean_log1p_in / df.groupby('gene').mean_log1p_in.transform('max')
    df.to_csv(tables / '06_dotplot.csv', index=False, float_format='%.10g')
    mat = df.set_index(['cluster', 'gene']).reindex(pd.MultiIndex.from_product([order, genes]))
    assert mat.notna().all().all()
    fig = plt.figure(figsize=(19.2, 11.6), facecolor='white')
    fig.text(.03, .943, '23 个常规簇的标记基因表达', fontsize=23, weight='bold')
    fig.text(.031, .902, '每簇选取两个代表基因。沿同一列比较各簇，点面积表示检出率，颜色表示该基因的相对表达。',
             color=MUTED, size=12)
    ax = fig.add_axes([.165, .15, .81, .69])
    palette = LinearSegmentedColormap.from_list('ocean', ['#e3edf1', '#8ecfca', '#26999a', '#175b83', '#13234e'])
    y, x = np.indices((len(order), len(genes)))
    for i, k in enumerate(order):
        if i % 2 == 0:
            ax.axhspan(i-.5, i+.5, color='#f4f8fa', lw=0)
        ax.axvline(i*2-.5, color=RULE, linewidth=.6)
        ax.text(2*i+.5, -.95, str(k), ha='center', va='center', fontsize=10, color=COLORS[k], weight='bold')
        ax.plot([2*i-.37, 2*i+1.37], [-.53]*2, color=COLORS[k], lw=2, clip_on=False)
    ax.text(-.95, -.95, '对应簇号', color=MUTED, ha='right', va='center', size=10)
    scale = 1.92
    points = ax.scatter(x.ravel(), y.ravel(), s=mat.detected_in_pct * scale,
                        c=mat.relative_expression, vmin=0, vmax=1, cmap=palette, lw=0)
    ax.set(xlim=(-.5, len(genes)-.5), ylim=(len(order)-.5, -.5))
    ax.set_yticks(range(len(order)), [f'{k}   {SHORT.get(k, ann.at[k, "label"])}' for k in order], size=10.3)
    ax.set_xticks(range(len(genes)), genes, rotation=56, ha='right', rotation_mode='anchor', size=10.3)
    ax.tick_params(length=0, pad=7)
    ax.spines[:].set_visible(False)
    fig.text(.034, .045, '簇内检出率', size=11, color=MUTED)
    for i, val in enumerate([10, 25, 50, 75, 100]):
        fx = .117 + i * .052
        ax.scatter(fx, .05, s=val * scale, transform=fig.transFigure, clip_on=False, c='#267b89', lw=0)
        fig.text(fx+.009, .05, f'{val}%', va='center', fontsize=10)
    fig.text(.415, .045, '平均 log1p 表达量 / 该基因最大簇均值', size=11, color=MUTED)
    bar = fig.colorbar(points, cax=fig.add_axes([.635, .044, .145, .012]), orientation='horizontal', ticks=[0, .5, 1])
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, pad=3)
    fig.text(.824, .045, '* 肿瘤上皮身份待验证', size=11, color=MUTED)
    fig.savefig(path, dpi=210, facecolor='white')
    plt.close(fig)
    print(f'点图核对 {len(order)} 簇 × {len(genes)} 个基因，共 {len(mat):,} 个值')
