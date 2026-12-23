"""任务 5 的描述统计。先检查表达和样本构成，最后才读取作者大类。"""

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


def read_obs_column(file, index, key):
    """仅按名称读取需要的列，并再次核对顺序。"""
    with h5py.File(file, 'r') as f:
        obs = f['obs']
        names = pd.Index(ad.io.read_elem(obs[obs.attrs['_index']]))
        assert index.is_unique and names.equals(index)
        values = pd.Series(ad.io.read_elem(obs[key]), index=index, name=key)
    assert not values.isna().any()
    return values


def cross_table(adata, resolutions, values):
    """各分辨率单独计数，按整数簇号排序，核对每个分组的列合计。"""
    counts = {}
    for resolution, key in resolutions.items():
        frame = pd.crosstab(adata.obs[key].astype(int), values).sort_index()
        frame.columns = frame.columns.astype(str)
        expected = values.value_counts().reindex(frame.columns)
        np.testing.assert_array_equal(frame.sum(axis=0).values, expected.values)
        assert frame.to_numpy().sum() == adata.n_obs
        counts[resolution] = frame
    return pd.concat(counts, names=['resolution', 'cluster'])


def sample_stats(sample_counts, n_obs):
    size = sample_counts.sum(axis=1)
    top = sample_counts.max(axis=1)
    frame = pd.DataFrame({
        'n_cells': size, 'cell_pct': 100 * size / n_obs,
        'n_samples': (sample_counts > 0).sum(axis=1),
        'top_sample': sample_counts.idxmax(axis=1), 'top_sample_n': top,
        'top_sample_pct': 100 * top / size,
        # 直接用计数判定边界，避免百分比四舍五入改变分组。
        'small_lt100': size < 100, 'large_gt30pct': size * 10 > n_obs * 3,
        'single_sample_ge90pct': top * 10 >= size * 9,
    })
    assert (frame.groupby(level=0).n_cells.sum() == n_obs).all()
    return frame


def adjacent_overlap(adata, resolutions):
    """逐对统计相邻分辨率的细胞重叠。分区可能重新划界。"""
    tables = []
    for lo, hi in zip(list(resolutions)[:-1], list(resolutions)[1:], strict=True):
        a = adata.obs[resolutions[lo]].astype(int).rename('from_cluster')
        b = adata.obs[resolutions[hi]].astype(int).rename('to_cluster')
        counts = pd.crosstab(a, b)
        assert counts.to_numpy().sum() == adata.n_obs
        table = counts.stack().rename('n_shared').reset_index()
        table = table[table.n_shared > 0].copy()
        table['from_pct'] = 100 * table.n_shared / table.from_cluster.map(counts.sum(axis=1))
        table['to_pct'] = 100 * table.n_shared / table.to_cluster.map(counts.sum(axis=0))
        table.insert(0, 'from_resolution', lo)
        table.insert(1, 'to_resolution', hi)
        tables.append(table.sort_values(['from_cluster', 'n_shared', 'to_cluster'],
                                        ascending=[True, False, True]))
    return pd.concat(tables, ignore_index=True)


def marker_candidates(adata, resolutions, norm, block_size=4096, top_n=10):
    """从全基因 log1p 表达中筛选描述性候选标记，不使用参考标签。"""
    n = adata.n_obs
    keys, groups = [], []
    offset = 0
    for resolution, key in resolutions.items():
        codes, levels = pd.factorize(adata.obs[key].astype(int), sort=True)
        assert codes.min() >= 0
        groups.append(codes + offset)
        keys.extend((resolution, int(label)) for label in levels)
        offset += len(levels)
    groups = np.stack(groups)
    sizes = np.bincount(groups.ravel(), minlength=len(keys))
    with h5py.File(norm, 'r') as f:
        assert adata.obs_names.equals(pd.Index(ad.io.read_elem(f['obs'][f['obs'].attrs['_index']])))
        genes = ad.io.read_elem(f['var'][f['var'].attrs['_index']])
        x = ad.io.sparse_dataset(f['X'])
        assert x.format == 'csr' and x.shape == (n, len(genes)) and 'log1p' in f['uns']
        sums = np.zeros((len(keys), len(genes)), dtype=np.float64)
        detected = np.zeros_like(sums)
        # 每块用三套簇归属同时汇总。仅将“簇 × 基因”的统计结果转成稠密数组。
        for start in range(0, n, block_size):
            end = min(n, start + block_size)
            block = x[start:end]
            block.sum_duplicates()
            block.eliminate_zeros()
            assert block.data.min() > 0 and np.isfinite(block.data).all()
            rows = groups[:, start:end].ravel()
            cols = np.tile(np.arange(end - start), len(groups))
            membership = sparse.csr_matrix((np.ones(rows.size), (rows, cols)),
                                           shape=(len(keys), end - start))
            sums += (membership @ block).toarray()
            block.data.fill(1)  # 仅改内存中的分块，用同一稀疏结构统计检出细胞数。
            detected += (membership @ block).toarray()
            if end == n or end % (block_size * 8) == 0:
                print(f'标记检查已汇总 {end:,}/{n:,} 个细胞，{len(genes):,} 个基因', flush=True)
    means = sums / sizes[:, None]
    results = []
    for resolution in resolutions:
        idx = np.array([i for i, (r, _) in enumerate(keys) if r == resolution])
        assert sizes[idx].sum() == n and (detected[idx] <= sizes[idx, None]).all()
        total, positive = sums[idx].sum(0), detected[idx].sum(0)
        if resolution == next(iter(resolutions)):
            check_sum, check_positive = total, positive
        else:
            np.testing.assert_allclose(total, check_sum)
            np.testing.assert_array_equal(positive, check_positive)
        for i in idx:
            outside = (total - sums[i]) / (n - sizes[i])
            delta = means[i] - outside
            eligible = np.flatnonzero((detected[i] * 10 >= sizes[i]) & (delta > 0))
            top = eligible[np.argsort(-delta[eligible], kind='stable')[:top_n]]
            # 与其他簇最高均值对照，区分共享的大类标记与簇内相对突出的表达。
            next_best = means[idx[idx != i]][:, top].max(0)
            for rank, (j, best) in enumerate(zip(top, next_best, strict=True), 1):
                results.append(dict(resolution=resolution, cluster=keys[i][1], rank=rank,
                                    gene=genes[j], mean_log1p_in=means[i, j], mean_log1p_out=outside[j],
                                    mean_difference=delta[j], max_other_cluster_mean=best,
                                    detected_in_pct=100 * detected[i, j] / sizes[i],
                                    detected_out_pct=100 * (positive[j] - detected[i, j]) / (n - sizes[i])))
    return pd.DataFrame(results)
