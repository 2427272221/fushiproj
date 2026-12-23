"""保留全基因表达与原始计数，在同一细胞顺序下附加降维和聚类结果。"""

from shutil import copyfile

import anndata as ad
import h5py
import numpy as np
import pandas as pd


def export_clustered(norm, batch, adata, resolutions, selected, target):
    if selected is not None and selected not in resolutions:
        raise ValueError('选定分辨率不在预设三档中')
    if target.resolve() in {batch.resolve(), norm.resolve()}:
        raise ValueError('目标文件不可覆盖输入')
    assert adata.uns['neighbors']['params']['use_rep'] == 'X_pca_harmony'
    assert list(adata.obs) == list(resolutions.values())
    # 复制压缩文件，避免同时将两份全基因表达矩阵和原始计数读入内存。
    temp = target.with_suffix('.tmp.h5ad')
    copyfile(norm, temp)
    with h5py.File(temp, 'r+') as out, h5py.File(batch, 'r') as src:
        obs = ad.io.read_elem(out['obs'])
        batch_ids = pd.Index(ad.io.read_elem(src['obs'][src['obs'].attrs['_index']]))
        assert obs.index.is_unique and obs.index.equals(adata.obs_names) and obs.index.equals(batch_ids)
        var = ad.io.read_elem(out['var'])
        hvg = var['highly_variable'].to_numpy()
        assert hvg.sum() == 3000 and var.index[hvg].equals(ad.io.read_elem(src['var']).index)
        np.testing.assert_array_equal(adata.obsm['X_pca_harmony'], src['obsm/X_pca_harmony'][()])
        print(f'细胞索引 {len(obs):,}，基因索引 {len(var):,}，其中高变基因 {hvg.sum():,} 个')
        obs = obs.join(adata.obs, validate='one_to_one')
        meta = dict(adata.uns['clustering'])
        meta['selection_status'] = 'pending' if selected is None else 'selected'
        if selected is not None:
            obs['leiden'] = obs[resolutions[selected]]
            ad.io.write_elem(out['uns'], 'leiden', adata.uns[resolutions[selected]])
            meta.update(selected_resolution=selected, selected_key=resolutions[selected])
        ad.io.write_elem(out, 'obs', obs)
        for section in ['obsm', 'obsp', 'uns']:
            for key, value in getattr(adata, section).items():
                ad.io.write_elem(out[section], key, meta if key == 'clustering' else value)
        # 仅聚类用的校正图占用默认键。保留任务 4 未校正坐标，方便后续 T/NK 复核。
        for key in ['X_pca', 'X_umap_uncorrected']:
            ad.io.write_elem(out['obsm'], key, src[f'obsm/{key}'][()])
        for key in ['pca', 'task4_pca', 'harmony']:
            ad.io.write_elem(out['uns'], key, ad.io.read_elem(src[f'uns/{key}']))
        # 载荷只在参与 PCA 的 3,000 行有值，映射到全基因索引，其他行填零。
        pcs = src['varm/PCs'][()]
        loadings = np.zeros((len(var), pcs.shape[1]), dtype=pcs.dtype)
        loadings[hvg] = pcs
        ad.io.write_elem(out['varm'], 'PCs', loadings)
        print('新增聚类列', list(adata.obs), '主分辨率', selected, '载荷', loadings.shape)

    # 写入后再由 AnnData 打开，核对表达层、邻居图、坐标与标签，最后替换目标文件。
    check = ad.read_h5ad(temp, backed='r')
    try:
        assert check.shape == (96699, 29634) and check.obs_names.equals(adata.obs_names)
        assert check.var_names.equals(var.index) and check.X.format == 'csr'
        counts = check.layers['counts']
        assert counts.shape == check.shape and np.issubdtype(counts.dtype, np.integer)
        assert check.uns['neighbors']['params'] == adata.uns['neighbors']['params']
        for key in adata.obsp:
            assert (check.obsp[key] != adata.obsp[key]).nnz == 0
        for key in adata.obsm:
            np.testing.assert_array_equal(check.obsm[key], adata.obsm[key])
        for key in resolutions.values():
            assert check.obs[key].equals(adata.obs[key])
        if selected is None:
            assert 'leiden' not in check.obs and 'selected_key' not in check.uns['clustering']
        else:
            assert check.obs['leiden'].equals(adata.obs[resolutions[selected]])
            assert check.uns['leiden']['params'] == check.uns[resolutions[selected]]['params']
            assert check.uns['clustering']['selected_resolution'] == selected
            assert check.uns['clustering']['selected_key'] == resolutions[selected]
            print(f"主列 leiden 与 {resolutions[selected]} 完全一致，共 {check.obs['leiden'].nunique()} 簇")
        print('回读通过', check.shape, 'X', check.X.format, check.X.dtype,
              'counts', counts.format, counts.dtype, '非零元', f'{counts.nnz:,}')
        print('坐标', list(check.obsm), '图', list(check.obsp), '选档状态', check.uns['clustering']['selection_status'])
    finally:
        check.file.close()
    temp.replace(target)
    print(f'已写入 {target.name}，{target.stat().st_size / 2**20:.1f} MiB')
