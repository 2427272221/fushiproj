"""任务 4a：用可核对的 CSV 绘制方差与双向载荷图。"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import PercentFormatter

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / 'results/tables'
FIGURES = ROOT / 'results/figures'
DARK, BLUE, TEAL, RED = '#162f46', '#285a9e', '#008278', '#bd4933'


def style(ax, title):
    ax.set_title(title, loc='left', pad=12, fontsize=13, weight='bold', color=DARK)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, colors=DARK, labelsize=10, pad=5)
    ax.grid(axis='y', color='#dee6ed', lw=0.8)
    ax.set_axisbelow(True)


def elbow(variance):
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.6))
    fig.subplots_adjust(left=.055, right=.98, top=.75, bottom=.15, wspace=.28)
    fig.text(.025, .91, 'GSE131907   /   PCA on 3,000 highly variable genes',
             color=DARK, weight='bold', size=17)
    for ax, start, title in zip(axes, [1, 10, 1],
                                ['Variance per PC', 'Detail from PC 10', 'Cumulative variance']):
        style(ax, title)
        cum = ax is axes[2]
        data = variance[variance.PC >= start]
        y = data['cumulative_variance_ratio' if cum else 'variance_ratio']
        color = TEAL if cum else BLUE
        ax.plot(data.PC, y, color=color, marker='o', ms=2.1, lw=1.6)
        ax.fill_between(data.PC, 0, y, color=color, alpha=.06)
        ax.set(xlim=(start-1, 101), ylim=(0, y.max()*1.12), xlabel='Number of PCs' if cum else 'PC')
        ax.set_xticks([start, 20, 40, 60, 80, 100])
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=2 if start==10 else 0))
        for pc in ([20, 30, 50, 100] if cum else [10, 20, 30, 50] if start == 10 else [1, 5, 10]):
            val = y[data.PC == pc].item()
            ax.scatter(pc, val, s=24, color=color, zorder=3)
            offsets = {20: (-31, 9), 30: (1, -18), 50: (-12, 10), 100: (-36, 8)}
            ax.annotate(f'{val:.1%}' if cum else f'{val:.2%}', (pc, val),
                        xytext=offsets[pc] if cum else (6, 6), textcoords='offset points',
                        color=color, weight='bold', size=9)
    fig.savefig(FIGURES / '04a_pca_elbow.png', dpi=160)
    plt.close(fig)


def loading_panels(table, pcs, name):
    # 每个 PC 分别画两端前十，统一横轴以便比较系数大小。
    fig, axes = plt.subplots(1, len(pcs), figsize=(5.1 * len(pcs), 6.6), layout='constrained')
    limit = 1.05 * table.loading.abs().max()
    for ax, pc in zip(axes, pcs):
        data = table[(table.PC == pc) & (table['rank'] <= 10)].sort_values('loading')
        colors = np.where(data.loading > 0, RED, BLUE)
        style(ax, f'PC {pc}    /    Top 10 per side')
        ax.grid(False)
        ax.barh(np.arange(len(data)), data.loading, color=colors, height=.72)
        ax.axvline(0, color=DARK, lw=.8)
        ax.set_yticks(np.arange(len(data)), data.gene)
        ax.set(xlim=(-limit, limit), xlabel='Signed loading')
    fig.savefig(FIGURES / name, dpi=150)
    plt.close(fig)


def main():
    FIGURES.mkdir(parents=True, exist_ok=True)
    variance = pd.read_csv(TABLES / '04a_pca_variance.csv')
    table = pd.read_csv(TABLES / '04a_pca_loadings_top20.csv')
    print(f'绘图输入：{len(variance)} 个 PC，{len(table)} 条有符号载荷')
    elbow(variance)
    loading_panels(table, [1, 2], '04a_pc1_pc2_loadings.png')
    loading_panels(table, [3, 4, 5], '04a_pc3_pc5_loadings.png')
    print('肘部图 1 张，PC1–5 正负载荷图 2 张')


if __name__ == '__main__':
    main()
