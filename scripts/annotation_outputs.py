"""任务 6 后半程。人工证据表写出后才能进入参考对照。"""

from shutil import copyfile

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from annotation_markers import marker_evidence
from cluster_metrics import read_obs_column


def freeze_annotations(adata, mapping, review_rows, review, tables, *, initial=False):
    """检查人工输入，固化注释与独立表达证据。本函数不接收作者注释。"""
    sizes = adata.obs.leiden.astype(int).value_counts().sort_index()
    if set(mapping) != set(sizes.index) - set(review_rows):
        raise ValueError('请先核对所有常规簇的人工决定')
    rows, evidence = [], []
    for k, n in sizes.items():
        hold = k in review_rows
        if hold:
            genes, note = review_rows[k]
            label, broad = review, None
        else:
            item = mapping[k]
            label, broad, genes, note = (item[key] for key in ('label', 'broad', 'markers', 'specificity'))
            if not isinstance(broad, str) or not broad.strip() or broad == review:
                raise ValueError(f'簇 {k} 缺少人工大类，不确定时可填写“疑似/混合”')
            broad = broad.strip()
        if not all(isinstance(s, str) and s.strip() for s in (label, note)):
            raise ValueError(f'簇 {k} 缺少注释名或表达特异性说明')
        if not isinstance(genes, (list, tuple)) or not 3 <= len(set(genes)) == len(genes) <= 5:
            raise ValueError(f'簇 {k} 需要 3–5 个不同的证据基因')
        evidence.extend((k, gene) for gene in genes)
        rows.append(dict(cluster=k, n_cells=n, label=label.strip(), broad=broad,
                         markers=', '.join(genes), specificity=note.strip(), include_in_major_stats=not hold))
    ann = pd.DataFrame(rows).set_index('cluster')
    measured = marker_evidence(adata, adata.uns['rank_genes_groups'], [g for _, g in evidence])
    measured = measured.set_index(['cluster', 'gene']).loc[evidence].reset_index()
    # 大类对照提前定义。保留浆细胞和平滑肌的细粒度名称，增殖簇保持为状态类。
    ann['lineage'] = ann.broad.replace({'浆细胞': 'B 谱系', 'B 细胞': 'B 谱系',
                                        '平滑肌细胞': '间质细胞', '成纤维细胞': '间质细胞'})
    display_pct = [f'{r.gene} {r.detected_in_pct:.1f}% / {r.detected_out_pct:.1f}%'
                   for r in measured.itertuples()]
    ann['detection_in_vs_out'] = pd.Series(display_pct).groupby(measured.cluster).agg('，'.join)
    prefix = '06_initial' if initial else '06'
    measured.to_csv(tables / f'{prefix}_annotation_evidence.csv', index=False, encoding='utf-8-sig', float_format='%.12g')
    ann.to_csv(tables / f'{prefix}_cluster_annotations.csv', encoding='utf-8-sig')
    print(f'已写出 {len(ann)} 簇的人工注释和 {len(measured)} 条基因证据')
    return ann


def compare_author(path, obs, ann, tables, *, initial=False):
    """先核对已保存的注释，再读取作者大类和亚型。保留全部未对齐的状态。"""
    prefix = '06_initial' if initial else '06'
    saved = pd.read_csv(tables / f'{prefix}_cluster_annotations.csv', index_col='cluster', keep_default_na=False)
    pd.testing.assert_frame_equal(saved, ann.fillna(''), check_dtype=False)
    author = read_obs_column(path, obs.index, 'Cell_type').astype(str)
    with h5py.File(path, 'r') as h:
        sub = pd.Series(ad.io.read_elem(h['obs/Cell_subtype']), index=obs.index, dtype='string').fillna('未提供')
    terms = {'T lymphocytes': 'T 细胞', 'B lymphocytes': 'B 细胞', 'NK cells': 'NK 细胞',
             'Myeloid cells': '髓系细胞', 'Epithelial cells': '上皮细胞', 'Fibroblasts': '成纤维细胞',
             'Endothelial cells': '内皮细胞', 'MAST cells': '肥大细胞'}
    assert set(author.unique()) == set(terms)
    clusters = obs.leiden.astype(int)
    use = clusters.map(ann.include_in_major_stats)
    ids = clusters[use].rename('cluster')
    manual = ids.map(ann.lineage).rename('manual')
    strict = author[use].map(terms)
    reference = strict.replace({'B 细胞': 'B 谱系', '成纤维细胞': '间质细胞'}).rename('reference')
    cross = pd.crosstab(manual, reference)
    by_cluster = pd.crosstab(ids, author[use])
    subtypes = pd.crosstab(ids, sub[use].rename('Cell_subtype'))
    assert cross.to_numpy().sum() == by_cluster.to_numpy().sum() == len(ids)
    assert subtypes.sum(axis=1).equals(by_cluster.sum(axis=1))
    assert len(ids) == int(ann.loc[ann.include_in_major_stats, 'n_cells'].sum())
    matched = manual.eq(reference)
    assert sum(cross.at[k, k] for k in set(cross.index) & set(cross.columns)) == matched.sum()
    cross.to_csv(tables / f'{prefix}_confusion_matrix.csv', encoding='utf-8-sig')
    by_cluster.to_csv(tables / '06_cluster_by_author.csv', encoding='utf-8-sig')
    subtypes.to_csv(tables / '06_cluster_by_subtype.csv', encoding='utf-8-sig')
    comparable = ~manual.isin(['增殖状态', 'NK/细胞毒 T 混合簇'])
    checks = {'共同谱系，完整分母严格同名': matched, '仅比较明确谱系': matched[comparable],
              '保留浆细胞和平滑肌的细分大类': ids.map(ann.broad).eq(strict)}
    metrics = pd.DataFrame([dict(comparison=name, n_matched=int(eq.sum()), n_cells=len(eq),
                                 agreement_pct=100 * eq.mean()) for name, eq in checks.items()])
    metrics.to_csv(tables / f'{prefix}_agreement_summary.csv', index=False, encoding='utf-8-sig', float_format='%.8f')
    stats = ann.loc[by_cluster.index, ['label', 'lineage', 'n_cells']].copy()
    stats['n_matched'] = matched.groupby(ids).sum()
    stats['n_different'] = stats.n_cells - stats.n_matched
    stats['agreement_pct'] = 100 * stats.n_matched / stats.n_cells
    stats.to_csv(tables / f'{prefix}_agreement_by_cluster.csv', encoding='utf-8-sig', float_format='%.8f')
    print(metrics.round(2).to_string(index=False))
    return cross, by_cluster, subtypes, stats, metrics, author


def boundary_evidence(adata, author, tables):
    """仅在完成对照后查看两个分歧簇的细胞内共检出，不更改人工映射。"""
    rows = []
    for k, genes in [(3, ['CD3D', 'CD3E', 'TRDC', 'NKG7', 'GNLY']),
                     (22, ['LILRA4', 'CLEC4C', 'JCHAIN', 'MS4A1', 'CD79A'])]:
        idx = adata.var_names.get_indexer(genes)
        assert (idx >= 0).all()
        mask = adata.obs.leiden.astype(int).eq(k)
        x = adata.X[:, idx][mask.to_numpy()].toarray()
        ref = author[mask].to_numpy()
        for name in np.unique(ref):
            block = x[ref == name]
            for gene, values in zip(genes, block.T, strict=True):
                rows.append((k, name, len(block), gene, int((values > 0).sum()),
                             100 * (values > 0).mean(), values.mean()))
    result = pd.DataFrame(rows, columns=['cluster', 'Cell_type', 'n_cells', 'gene', 'detected_n',
                                        'detected_pct', 'mean_log1p'])
    result.to_csv(tables / '06_boundary_evidence.csv', index=False, float_format='%.8f')
    return result


def save_annotated(source, target, obs, ann):
    """复制完整输入，仅更新细胞表与注释元数据，保留原始计数及两套坐标。"""
    if source.resolve() == target.resolve():
        raise ValueError('不能覆盖聚类对象')
    tmp = target.with_suffix('.tmp.h5ad')
    copyfile(source, tmp)
    with h5py.File(tmp, 'r+') as f:
        frame = ad.io.read_elem(f['obs'])
        assert frame.index.equals(obs.index) and frame.leiden.equals(obs.leiden)
        ids = frame.leiden.astype(int)
        frame['cell_type_manual'] = ids.map(ann.label).astype('category')
        frame['cell_type_broad'] = ids.map(ann.broad).astype('category')
        frame['cell_type_lineage'] = ids.map(ann.lineage).astype('category')
        frame['include_in_major_stats'] = ids.map(ann.include_in_major_stats)
        assert frame.cell_type_manual.notna().all()
        assert frame.cell_type_broad.notna().equals(frame.include_in_major_stats)
        ad.io.write_elem(f, 'obs', frame)
        ad.io.write_elem(f['uns'], 'annotation', dict(groupby='leiden', resolution=0.8,
                         method='manual', author_labels_used_for_initial_naming=False,
                         revision_after_reference='3: NK/细胞毒 T 混合簇',
                         evidence='results/tables/06_annotation_evidence.csv',
                         review_clusters=ann.index[~ann.include_in_major_stats].to_numpy()))
    with h5py.File(tmp, 'r') as h, h5py.File(source, 'r') as original:
        check = ad.io.read_elem(h['obs'])
        pd.testing.assert_frame_equal(check, frame)
        for key in ['X', 'layers/counts', 'obsm/X_umap', 'obsp/connectivities']:
            assert key in h and h[key].attrs.get('encoding-type') == original[key].attrs.get('encoding-type')
    tmp.replace(target)
    print(f'已核验 {target.name}，保留 {len(frame):,} 个细胞，计入大类 {frame.include_in_major_stats.sum():,} 个')
