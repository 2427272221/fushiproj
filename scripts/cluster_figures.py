"""任务 5 的 UMAP 和簇诊断图，三档共享布局、坐标范围和细胞绘制顺序。"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import patheffects as pe
from matplotlib.colors import to_rgb
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree

from batch_figures import INK, GRAY, LIGHT, AFTER, SAMPLES

ALERT = '#be442b'
COLORS = SAMPLES + [
    '#386998', '#ba5f93', '#479f60', '#3e3259', '#225556', '#cf754c',
    '#b6a131', '#4392a1', '#593f2a', '#8f3535', '#337e46', '#707cc7',
    '#9a859d', '#82b48c', '#ed817b', '#885162', '#783fb5', '#3664d9',
    '#278273', '#b98653', '#346755', '#f38854', '#a96c9e', '#326276',
]


def cluster_colors(adata, resolutions):
    # 相邻面板按共有细胞数做一对一最大权匹配，颜色只辅助追踪，不改变簇号。
    colors = {}
    previous = None
    for r, key in resolutions.items():
        labels = adata.obs[key].astype(int)
        palette = {}
        if previous is not None:
            overlap = pd.crosstab(previous, labels)
            i, j = linear_sum_assignment(overlap.to_numpy(), maximize=True)
            for a, b in zip(i, j, strict=True):
                if overlap.iat[a, b]:
                    palette[overlap.columns[b]] = prior[overlap.index[a]]
        available = iter(c for c in COLORS if c not in palette.values())
        for label in sorted(labels.unique()):
            if label not in palette:
                palette[label] = next(available)
        colors[r] = palette
        previous, prior = labels, palette
    return colors


def label_positions(xy, labels, scale):
    # 优先标注小簇，在簇内找接近中位位置、局部密度高且不遮挡已有编号的细胞。
    placed = {}
    for group in labels.value_counts(ascending=True).index:
        points = xy[labels.to_numpy() == group]
        center = np.median(points, axis=0)
        sample = points[::max(1, len(points) // 750)]
        radius = cKDTree(points).query(sample, k=[min(45, len(points))])[0][:, 0]
        score = np.linalg.norm(sample - center, axis=1) + 2 * radius
        if placed:
            distances = cKDTree(list(placed.values())).query(sample)[0]
            score += 20 * np.maximum(0, scale * .061 - distances)
        placed[group] = sample[score.argmin()]
    return placed


def umap_comparison(adata, resolutions, stats, colors, path):
    xy = adata.obsm['X_umap']
    order = np.random.default_rng(adata.uns['clustering']['seed']).permutation(len(xy))
    span = np.ptp(xy, axis=0).max()
    center = (xy.max(0) + xy.min(0)) / 2
    fig, axes = plt.subplots(1, 3, figsize=(18, 7.75))
    fig.subplots_adjust(left=.025, right=.98, top=.80, bottom=.118, wspace=.07)
    fig.text(.025, .934, 'Leiden partitions on the Harmony graph', size=19, color=INK, weight='bold')
    fig.text(.025, .889, f'GSE131907     /     {adata.n_obs:,} cells     /     30 PCs     /     15 neighbors'
             '     /     seed 0     /     shared UMAP', size=11, color=GRAY)
    for ax, (r, key) in zip(axes, resolutions.items(), strict=True):
        frame = stats.loc[r]
        labels = adata.obs[key].astype(int)
        palette = colors[r]
        rgb = np.array([to_rgb(palette[g]) for g in labels])
        ax.scatter(*xy[order].T, c=rgb[order], lw=0, alpha=.79, s=1.55, rasterized=True)
        positions = label_positions(xy, labels, span)
        for group, point in positions.items():
            ax.text(*point, str(group), ha='center', va='center', color=INK, fontsize=10,
                    weight='bold', path_effects=[pe.withStroke(linewidth=3, foreground='white')])
        ax.set_aspect('equal', adjustable='box')
        ax.set(xlim=center[0] + np.array([-.54, .54]) * span,
               ylim=center[1] + np.array([-.54, .54]) * span, xticks=[], yticks=[])
        ax.spines[['top', 'right']].set_visible(False)
        for spine in ax.spines.values():
            spine.set_color('#c1cfd8')
        ax.set_title(f'Resolution {r}', loc='left', fontsize=14, weight='bold', color=AFTER, pad=11)
        ax.set_title(f'{len(frame)} clusters', loc='right', fontsize=12, color=INK, pad=11)
        ax.text(0, -.054, f'Range   {frame.n_cells.min():,} – {frame.n_cells.max():,} cells',
                color=INK, fontsize=10.5, transform=ax.transAxes)
        ax.text(1, -.054, f'Median   {frame.n_cells.median():,.0f}', ha='right',
                color=INK, fontsize=10.5, transform=ax.transAxes)
    fig.text(.025, .026, 'Numbers are local cluster IDs. Colors follow maximum cell overlap across adjacent panels.'
             '   UMAP distances are for visualization only.', color=GRAY, size=10)
    fig.savefig(path, dpi=185)
    plt.close(fig)
    print(f'{path.name}，三个面板各 {len(order):,} 个细胞')


def cluster_diagnostics(stats, colors, path):
    # 对齐每一簇的细胞数、最大样本占比与作者大类纯度，三个面板使用相同尺度。
    n_rows = stats.groupby(level=0).size().max()
    height = 2.75 + .266 * n_rows
    fig, axes = plt.subplots(1, 3, figsize=(18, height))
    fig.subplots_adjust(left=.025, right=.982, top=1 - 1.80 / height,
                        bottom=.76 / height, wspace=.085)
    fig.text(.025, 1 - .43 / height, 'Cluster size and composition', color=INK, weight='bold', size=19)
    fig.text(.025, 1 - .78 / height,
             'Bars show cell counts on a shared scale. Dots show percentages from 0 to 100. '
             'The dashed line marks 90% from one sample.', color=GRAY, size=11)
    for ax, (r, frame) in zip(axes, stats.groupby(level=0), strict=True):
        frame = frame.droplevel(0)
        ax.axis('off')
        ax.set_xlim(-.25, 10.45)
        ax.set_ylim(n_rows - .45, -.55)
        ax.text(0, -1.91, f'Resolution {r}', size=13, color=AFTER, weight='bold')
        ax.text(10.4, -1.91, f'{len(frame)} clusters', ha='right', size=11, color=INK)
        for loc, label in [(0, 'ID'), (1.05, 'Cells'), (4.47, 'Top sample'), (7.83, 'Purity')]:
            ax.text(loc, -.80, label, color=GRAY, size=10, weight='bold')
        ax.hlines(-.50, 0, 10.42, colors='#bdccd4', lw=.85)
        track_width = 1.61
        ax.vlines(4.47 + .9 * track_width, -.5, len(frame) - .5, color='#e49f86', lw=1.15,
                  linestyles='--', zorder=1)
        for i, (cluster, row) in enumerate(frame.iterrows()):
            col = colors[r][cluster]
            ax.text(.37, i, str(cluster), ha='right', va='center', color=INK, weight='bold', size=9.5)
            ax.barh(i, row.n_cells / stats.n_cells.max() * 1.95, height=.55, left=.65, color=col)
            ax.text(3.88, i, f'{row.n_cells:,}', color=ALERT if row.small_lt100 or row.large_gt30pct else INK,
                    ha='right', va='center', size=9.5)
            for start, pct, color in [(4.47, row.top_sample_pct, ALERT if row.single_sample_ge90pct else '#4675a6'),
                                      (7.83, row.purity_pct, AFTER)]:
                ax.hlines(i, start, start + track_width, colors=LIGHT, lw=1.7, zorder=0)
                ax.scatter(start + track_width * pct / 100, i, s=23, color=color, lw=0, zorder=2)
                ax.text(start + 2.65, i, f'{pct:.1f}', color=color, size=9, ha='right', va='center')
    fig.text(.025, .33 / height,
             'Purity is the share of the largest author cell type in each cluster. '
             'Author labels are shown for evaluation only.   Red counts flag <100 cells or >30% of all cells.',
             color=GRAY, size=10)
    fig.savefig(path, dpi=165)
    plt.close(fig)
    print(f'{path.name}，共 {len(stats)} 行逐簇诊断')
