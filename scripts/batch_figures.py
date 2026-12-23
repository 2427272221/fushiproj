"""任务 4b：统一着色与绘图顺序，展示样本、来源及参考细胞大类。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb

FIGURES = Path(__file__).resolve().parents[1] / 'results/figures'
INK, GRAY, LIGHT = '#162f46', '#526a7c', '#e5ecf0'
BEFORE, AFTER = '#3866a0', '#00796e'
ORIGINS = {'nLung': '#3169ac', 'tLung': '#d64c2e', 'tL/B': '#099779'}
# 26 个样本各用一种颜色，避免 tab20 循环或插值造成重色。
SAMPLES = [
    '#06569b', '#e88829', '#299e85', '#b84072', '#7b57a9', '#8f7336',
    '#239ace', '#ba4131', '#81ab36', '#4f537b', '#df85ae',
    '#275b51', '#f1b832', '#5f3590', '#47bdb9', '#a64a0b', '#bfa1dd',
    '#1d3772', '#91b9ee', '#7b263e', '#a3a35a', '#d64e90',
    '#555c64', '#b4876c', '#e73921', '#62a34d',
]
TYPES = ['#8655a8', '#459b46', '#c74823', '#ba8031', '#cf5298', '#178d94', '#4283ce', '#254375']


def legend_entry(ax, x, y, color, label, size=10):
    ax.scatter(x, y, s=43, color=color, lw=0, transform=ax.transAxes)
    ax.text(x + .04, y, label, va='center', color=INK, fontsize=size, transform=ax.transAxes)


def panel(ax, xy, labels, palette, order):
    # 所有细胞均入图，用同一随机顺序减轻按样本存储导致的覆盖偏差。
    codes = pd.Categorical(labels, categories=list(palette)).codes
    if np.any(codes < 0):
        raise ValueError(f'{labels.name} 中有未映射类别')
    colors = np.array([to_rgb(c) for c in palette.values()])[codes]
    ax.scatter(*xy[order].T, c=colors[order], s=1.35, alpha=.74, lw=0, rasterized=True)
    ax.set_aspect('equal', adjustable='box')
    ax.margins(.035)
    ax.set(xticks=[], yticks=[], xlabel='UMAP 1', ylabel='UMAP 2')
    ax.tick_params(length=0)
    ax.spines[['top', 'right']].set_visible(False)
    for spine in ax.spines.values():
        spine.set_color('#c1cfd8')
    ax.xaxis.label.set_color(GRAY)
    ax.yaxis.label.set_color(GRAY)


def layout(work, rows, title):
    n_pcs = work.uns['harmony']['n_pcs']
    fig, axes = plt.subplots(rows, 3, figsize=(15, rows * 5.1 + 1.35), squeeze=False,
                             gridspec_kw={'width_ratios': [1, 1, .93]})
    fig.subplots_adjust(left=.04, right=.99, bottom=.56/fig.get_figheight(),
                        top=1-1.04/fig.get_figheight(), wspace=.13, hspace=.16)
    fig.text(.025, 1-.33/fig.get_figheight(), title, weight='bold', color=INK, size=17)
    fig.text(.025, 1-.59/fig.get_figheight(),
             f'GSE131907     /     {work.n_obs:,} cells     /     {n_pcs} PCs     /     '
             '15 neighbors     /     Harmony by Sample', color=GRAY, size=10.5)
    for j, (label, col) in enumerate([('Uncorrected', BEFORE), ('Harmony', AFTER)]):
        axes[0, j].set_title(label, loc='left', pad=8, fontsize=13, weight='bold', color=col)
    for legend in axes[:, 2]:
        legend.axis('off')
    return fig, axes


def compare(work, diagnostics):
    FIGURES.mkdir(parents=True, exist_ok=True)
    obs = work.obs
    n_pcs = work.uns['harmony']['n_pcs']
    samples = [s for origin in ORIGINS for s in sorted(obs.loc[obs.Sample_Origin == origin, 'Sample'].unique())]
    sample_colors = dict(zip(samples, SAMPLES, strict=True))
    cell_colors = dict(zip(sorted(obs.Cell_type.unique()), TYPES, strict=True))
    coords = [work.obsm[f'X_umap_{k}'] for k in ('uncorrected', 'harmony')]
    order = np.random.default_rng(0).permutation(work.n_obs)
    print(f'每面板 {len(order):,} 个细胞，样本 {len(sample_colors)} 色，来源 {len(ORIGINS)} 色，'
          f'作者注释 {len(cell_colors)} 色')
    fig, axes = layout(work, 2, 'Sample mixing and tissue origin')
    for j, xy in enumerate(coords):
        panel(axes[0, j], xy, obs.Sample, sample_colors, order)
        panel(axes[1, j], xy, obs.Sample_Origin, ORIGINS, order)
    legend = axes[0, 2]
    legend.set_title('Sample', loc='left', fontsize=13, weight='bold', color=INK, pad=8)
    for i, (label, color) in enumerate(sample_colors.items()):
        legend_entry(legend, .025+.49*(i//13), .954-.072*(i%13), color, label, 9.6)
    legend = axes[1, 2]
    legend.set_title('Sample origin', loc='left', color=INK, fontsize=13, weight='bold', pad=6)
    for i, (label, color) in enumerate(ORIGINS.items()):
        cells = obs.loc[obs.Sample_Origin == label]
        entry = f'{label:<8}   {len(cells):,} cells   /   {cells.Sample.nunique()} samples'
        legend_entry(legend, .025, .928-.089*i, color, entry)
    # 高维图上的局部一致性独立于 UMAP 在纸面上的旋转与平移。
    row = diagnostics[diagnostics.group_by == 'all'].iloc[0]
    legend.text(0, .56, 'Mean neighbor weight', color=INK, fontsize=12, weight='bold', transform=legend.transAxes)
    for x, txt, color in [(.645, 'Before', BEFORE), (.94, 'After', AFTER)]:
        legend.text(x, .475, txt, ha='right', weight='bold', fontsize=10, color=color, transform=legend.transAxes)
    for i, (key, name) in enumerate([('sample', 'Same sample'), ('origin', 'Same origin'), ('type', 'Same cell type')]):
        y = .39 - .085*i
        legend.text(0, y, name, color=INK, transform=legend.transAxes)
        for x, step in [(.645, 'before'), (.94, 'after')]:
            val = row[f'{step}_same_{key}_pct']
            legend.text(x, y, f'{val:.2f}%', ha='right', color=INK, transform=legend.transAxes)
    legend.text(0, .013, 'Weights come from the two PC graphs.\nUMAP axes are fitted independently.',
                fontsize=9.5, linespacing=1.5, color=GRAY, transform=legend.transAxes)
    path = FIGURES / f'04b_umap_comparison_pc{n_pcs:03d}.png'
    fig.savefig(path, dpi=160)
    plt.close(fig)
    print(f'样本与来源对比：{path.name}')

    fig, axes = layout(work, 1, 'Reference cell types before and after integration')
    for j, xy in enumerate(coords):
        panel(axes[0, j], xy, obs.Cell_type, cell_colors, order)
    legend = axes[0, 2]
    legend.set_title('Same-type neighbor weight', loc='left', color=INK, fontsize=12, weight='bold', pad=8)
    stats = diagnostics[diagnostics.group_by == 'Cell_type'].set_index('group')
    for x, txt, color in [(.73, 'Before', BEFORE), (.97, 'After', AFTER)]:
        legend.text(x, .94, txt, ha='right', weight='bold', color=color, transform=legend.transAxes)
    for i, (label, color) in enumerate(cell_colors.items()):
        y = .848 - .097*i
        legend_entry(legend, .017, y, color, label, 9.6)
        for x, step in [(.73, 'before'), (.97, 'after')]:
            value = stats.loc[label, f'{step}_same_type_pct']
            legend.text(x, y, f'{value:.1f}%', ha='right', va='center', color=INK, transform=legend.transAxes)
    legend.text(0, .007, 'Author labels are used for evaluation only.', fontsize=9.5, color=GRAY,
                transform=legend.transAxes)
    path = FIGURES / f'04b_umap_cell_types_pc{n_pcs:03d}.png'
    fig.savefig(path, dpi=160)
    plt.close(fig)
    print(f'作者细胞大类对比：{path.name}')
