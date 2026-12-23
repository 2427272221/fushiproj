"""任务 4b：在同样数量的 PC 上分别建图，保存未校正与 Harmony 两套结果。"""

import argparse
from pathlib import Path

import anndata as ad
import harmonypy as hm
import numpy as np
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
PCA = ROOT / 'data/interim/04a_pca.h5ad'
SEED = 0
N_NEIGHBORS = 15


def output_path(n_pcs: int, corrected: bool) -> Path:
    if corrected:
        return ROOT / f'data/processed/adata_pca_batch_pc{n_pcs:03d}.h5ad'
    return ROOT / f'data/interim/04b_uncorrected_pc{n_pcs:03d}.h5ad'


def run_branch(n_pcs: int, corrected: bool) -> Path:
    # 先写未校正检查点。第二步保留原坐标和图，另开键存储 Harmony 结果。
    source = output_path(n_pcs, False) if corrected else PCA
    work = ad.read_h5ad(source)
    if not 2 <= n_pcs <= work.obsm['X_pca'].shape[1]:
        raise ValueError('比较使用的 PC 数须在 2 到已计算的 PC 数之间')
    tag = 'harmony' if corrected else 'uncorrected'
    basis = 'X_pca_harmony' if corrected else 'X_pca'
    graph = f'neighbors_{tag}'
    embedding = f'X_umap_{tag}'
    print(f'{tag}：{work.n_obs:,} 个细胞，{work.obs.Sample.nunique()} 个样本，前 {n_pcs} 个 PC')
    if corrected:
        if work.uns['neighbors_uncorrected']['params']['n_pcs'] != n_pcs:
            raise ValueError('未校正图的维数与 Harmony 输入不一致')
        # harmonypy 2.1.0 已返回细胞 × PC，避免再次转置；只把样本传给模型。
        scores = work.obsm['X_pca'][:, :n_pcs].copy()
        result = hm.run_harmony(scores, work.obs[['Sample']], 'Sample', max_iter_harmony=20,
                                random_state=SEED, ncores=4, verbose=False)
        adjusted = np.array(result.Z_corr, dtype=np.float32, order='C', copy=True)
        np.testing.assert_allclose(result.Z_orig, scores, rtol=1e-5, atol=1e-6)
        if adjusted.shape != scores.shape or not np.isfinite(adjusted).all():
            raise ValueError('Harmony 坐标形状或数值异常')
        work.obsm[basis] = adjusted
        objective = np.array(result.objective_harmony)
        work.uns['harmony'] = dict(key='Sample', max_iter_harmony=20, seed=SEED,
                                   n_pcs=n_pcs, ncores=4, objective=objective)
        print(f'Harmony 输出 {adjusted.shape}，迭代 {len(objective)-1}/20，'
              f'目标函数 {objective[0]:.3f} → {objective[-1]:.3f}')
        del result
    print(f'用 {basis} 构图，n_neighbors={N_NEIGHBORS}，随机种子={SEED}')
    sc.pp.neighbors(work, use_rep=basis, n_pcs=n_pcs, n_neighbors=N_NEIGHBORS,
                    random_state=SEED, key_added=graph)
    distances = work.obsp[work.uns[graph]['distances_key']]
    print(f'距离矩阵 {distances.shape}，稀疏存储项数={distances.nnz:,}，开始 UMAP')
    sc.tl.umap(work, neighbors_key=graph, key_added=embedding, min_dist=0.5,
               spread=1.0, maxiter=200, random_state=SEED)
    xy = work.obsm[embedding]
    if xy.shape != (work.n_obs, 2) or not np.isfinite(xy).all():
        raise ValueError(f'{embedding} 坐标无效')
    work.uns[embedding]['params'].update(min_dist=0.5, spread=1.0, maxiter=200, neighbors_key=graph)
    target = output_path(n_pcs, corrected)
    temporary = target.with_suffix('.tmp.h5ad')
    work.write_h5ad(temporary)
    temporary.replace(target)
    print(f'{embedding} {xy.shape}，写入 {target.relative_to(ROOT)}，'
          f'{target.stat().st_size/2**20:.1f} MiB')
    return target


def select_embedding(work, n_pcs: int | None, use_harmony: bool | None):
    """两项决策均明确后，返回下游坐标和对应图的键，始终保留两套原始结果。"""
    if n_pcs is None or use_harmony is None:
        return None
    if type(use_harmony) is not bool:
        raise ValueError('use_harmony 应为 True、False 或 None')
    tag = 'harmony' if use_harmony else 'uncorrected'
    graph = f'neighbors_{tag}'
    params = work.uns[graph]['params']
    if params['n_pcs'] != n_pcs:
        raise ValueError('所选维数和已计算的邻居图不符，请按新维数重跑两套图')
    coords = work.obsm[params['use_rep']][:, :n_pcs]
    return coords, graph, f'X_umap_{tag}'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n-pcs', type=int, required=True)
    parser.add_argument('--step', choices=['both', 'uncorrected', 'harmony'], default='both')
    args = parser.parse_args()
    if args.step in ('both', 'uncorrected'):
        run_branch(args.n_pcs, False)
    if args.step in ('both', 'harmony'):
        run_branch(args.n_pcs, True)
