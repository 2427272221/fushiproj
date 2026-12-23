"""任务 4b：在两张高维邻居图上度量样本混合及参考注释保留。"""

from pathlib import Path

import numpy as np
import pandas as pd

TABLES = Path(__file__).resolve().parents[1] / 'results/tables'
FIELDS = {'Sample': 'sample', 'Sample_Origin': 'origin', 'Cell_type': 'type'}


def local_fractions(work, tag):
    # 使用构建 UMAP 的连接权重，删除自环，再按行归一。每个细胞在汇总时等权。
    key = work.uns[f'neighbors_{tag}']['connectivities_key']
    graph = work.obsp[key].tocsr(copy=True)
    graph.setdiag(0)
    graph.eliminate_zeros()
    rows = np.repeat(np.arange(work.n_obs), np.diff(graph.indptr))
    cols = graph.indices
    weights = graph.data.astype(float)

    def total(mask):
        return np.bincount(rows[mask], weights=weights[mask], minlength=work.n_obs)

    strength = total(slice(None))
    if not np.all(strength > 0):
        raise ValueError('图中存在孤立细胞或非有限权重')
    print(f'{tag}：{work.n_obs:,} 个细胞，去自环后 {graph.nnz:,} 个非零连接，'
          f'每行非零数中位数 {np.median(np.diff(graph.indptr)):.0f}')
    matches = {}
    metrics = pd.DataFrame(index=work.obs_names)
    for key, label in FIELDS.items():
        codes = pd.factorize(work.obs[key])[0]
        matches[label] = codes[rows] == codes[cols]
        metrics[f'same_{label}_pct'] = 100 * total(matches[label]) / strength

    # 在相同来源和作者细胞大类的邻居内再比较样本，尽量减少组成差异的干扰。
    eligible = matches['origin'] & matches['type']
    denom = total(eligible)
    metrics['within_origin_type_sample_pct'] = np.divide(
        100 * total(eligible & matches['sample']), denom,
        out=np.full(work.n_obs, np.nan), where=denom > 0,
    )
    return metrics


def summarize(work):
    if work.obs.groupby('Sample', observed=True).Sample_Origin.nunique().max() != 1:
        raise ValueError('存在跨来源样本，请核对注释')
    before = local_fractions(work, 'uncorrected')
    after = local_fractions(work, 'harmony')
    # 两套图在同一批有合格邻居的细胞上比较条件比例，保留有效分母。
    conditional = 'within_origin_type_sample_pct'
    valid = before[conditional].notna() & after[conditional].notna()
    for frame in (before, after):
        frame.loc[~valid, conditional] = np.nan
    print(f'两图均有同来源且同大类邻居的细胞：{valid.sum():,}/{work.n_obs:,}')
    rows = []
    groups = [('all', 'all', work.obs_names)]
    for key in FIELDS:
        for name, ids in work.obs.groupby(key, observed=True).groups.items():
            groups.append((key, name, ids))
    for level, name, ids in groups:
        row = dict(group_by=level, group=name, n_cells=len(ids), n_matched=int(valid.loc[ids].sum()))
        for column in before.columns:
            row[f'before_{column}'] = before.loc[ids, column].mean()
            row[f'after_{column}'] = after.loc[ids, column].mean()
        rows.append(row)
    table = pd.DataFrame(rows)
    n_pcs = work.uns['harmony']['n_pcs']
    table.insert(0, 'n_pcs', n_pcs)
    TABLES.mkdir(parents=True, exist_ok=True)
    path = TABLES / f'04b_batch_diagnostics_pc{n_pcs:03d}.csv'
    table.to_csv(path, index=False, float_format='%.6f')
    print(f'邻域诊断 {len(table)} 行，{path.name}')
    print(table.iloc[0].to_string())
    return table
