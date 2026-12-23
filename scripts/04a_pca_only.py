"""任务 4a：从标准化矩阵只取高变基因，计算 100 个 PC，保存轻量中间结果。"""

from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'data/processed/adata_norm.h5ad'
CACHE = ROOT / 'data/interim/04a_pca.h5ad'
TABLES = ROOT / 'results/tables'
N_COMPS = 100
SEED = 0


def read_hvgs() -> ad.AnnData:
    # 只读 X 和必要注释。逐块截取列后才转稠密，避免载入完整 counts 层。
    with h5py.File(INPUT, 'r') as f:
        x = ad.io.sparse_dataset(f['X'])
        obs = ad.io.read_elem(f['obs'])[['Sample', 'Sample_Origin', 'Cell_type']].copy()
        var = ad.io.read_elem(f['var'])
        mask = var['highly_variable'].to_numpy(dtype=bool)
        print(f'输入 {x.shape}，X={x.format} {x.dtype}，HVG={mask.sum():,}，'
              f'样本={obs.Sample.nunique()}，来源={obs.Sample_Origin.nunique()}')
        if x.shape != (96699, 29634) or mask.sum() != 3000 or x.format != 'csr':
            raise ValueError('输入形状、HVG 数量或稀疏格式与任务 3 不符')
        if not obs.index.is_unique or not var.index.is_unique or obs.isna().any().any():
            raise ValueError('存在重复细胞或基因名，或必要注释缺失')
        if obs.Sample.nunique() != 26 or set(obs.Sample_Origin) != {'nLung', 'tLung', 'tL/B'}:
            raise ValueError('请核对任务 3 的样本和来源')
        print(obs.groupby('Sample_Origin', observed=True).Sample.agg(['size', 'nunique']))
        dense = np.empty((len(obs), int(mask.sum())), dtype=np.float32)
        for start in range(0, len(obs), 4096):
            stop = min(start + 4096, len(obs))
            x[start:stop, :][:, mask].toarray(out=dense[start:stop])
        print(f'HVG 子矩阵 {dense.shape}，{dense.dtype}，占用 {dense.nbytes / 2**30:.3f} GiB')
    return ad.AnnData(dense, obs=obs, var=var.loc[mask, ['highly_variable_rank']].copy())


def export_pca(work: ad.AnnData) -> None:
    pca = work.uns['pca']
    ratio = pca['variance_ratio'].astype(float)
    variance = pd.DataFrame({
        'PC': np.arange(1, N_COMPS + 1), 'variance': pca['variance'],
        'variance_ratio': ratio, 'cumulative_variance_ratio': ratio.cumsum(),
    })
    if not (np.all(ratio > 0) and np.all(np.diff(ratio) <= 0) and ratio.sum() <= 1):
        raise ValueError('方差贡献率异常')
    variance.to_csv(TABLES / '04a_pca_variance.csv', index=False)
    print(variance[variance.PC.isin([1, 2, 5, 10, 20, 30, 40, 50, 100])].to_string(index=False))

    # 每侧按载荷绝对值从大到小排序，另附该 PC 全部基因中的绝对值名次。
    rows = []
    for pc in range(1, 6):
        weights = work.varm['PCs'][:, pc - 1]
        order = np.argsort(-np.abs(weights), kind='stable')
        abs_rank = np.argsort(order) + 1
        for side, sign in [('positive', 1), ('negative', -1)]:
            top = order[sign * weights[order] > 0][:20]
            if len(top) != 20:
                raise ValueError(f'PC{pc} 的 {side} 方向不足 20 个基因')
            for rank, i in enumerate(top, start=1):
                rows.append((pc, side, rank, work.var_names[i], weights[i], abs_rank[i]))
            print(f'PC{pc} {side} Top 5：{", ".join(work.var_names[top[:5]])}')
    table = pd.DataFrame(rows, columns=['PC', 'side', 'rank', 'gene', 'loading', 'abs_rank'])
    table.to_csv(TABLES / '04a_pca_loadings_top20.csv', index=False)
    print(f'肘部表 {len(variance)} 行，载荷表 {len(table)} 行（5 × 2 × 20）')


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    work = read_hvgs()
    sc.pp.scale(work, zero_center=True, max_value=10)
    print(f'缩放后 {work.shape}，取值范围 [{work.X.min():.3f}, {work.X.max():.3f}]，'
          f'零方差基因数={(work.var["std"] == 0).sum()}')
    print(f'计算 PCA，主成分数={N_COMPS}，随机种子={SEED}')
    sc.pp.pca(work, n_comps=N_COMPS, svd_solver='randomized', random_state=SEED)
    work.X = None  # 下游只使用主成分和注释，释放稠密表达矩阵。
    coords = work.obsm['X_pca']
    if coords.shape != (work.n_obs, N_COMPS) or not np.isfinite(coords).all():
        raise ValueError('PCA 坐标形状或数值异常')
    print(f'PCA 坐标 {coords.shape}，载荷 {work.varm["PCs"].shape}')
    export_pca(work)
    work.uns['task4_pca'] = dict(seed=SEED, scale_max=10, solver='randomized', n_comps=N_COMPS)
    temporary = CACHE.with_suffix('.tmp.h5ad')
    work.write_h5ad(temporary)
    temporary.replace(CACHE)
    print(f'仅存降维与注释，{CACHE.relative_to(ROOT)}，{CACHE.stat().st_size / 2**20:.1f} MiB')


if __name__ == '__main__':
    main()
