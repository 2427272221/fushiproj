"""任务 6 的表达证据。只使用 X、leiden、Sample 和逐簇秩和检验结果。"""

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import false_discovery_control


def verify_rankings(adata, ranks):
    """用双精度独立复算入选基因的并列秩分数，并核查完全未检出基因。"""
    from scipy.stats import rankdata, tiecorrect

    zero = adata.var_names[np.diff(adata.X.indptr) == 0]
    count = 0
    for key in ranks['names'].dtype.names:
        names = pd.Index(ranks['names'][key])
        assert names.is_unique and names.difference(adata.var_names).empty
        pos = names.get_indexer(zero)
        assert (pos >= 0).all()
        for field in ('scores', 'pvals', 'pvals_adj', 'logfoldchanges'):
            values = ranks[field][key]
            assert np.isfinite(values).all()
            if field != 'logfoldchanges':
                assert (values[pos] == (0 if field == 'scores' else 1)).all()
        mask = adata.obs.leiden.to_numpy() == key
        n = int(mask.sum())
        m = adata.n_obs - n
        for j, gene in enumerate(names[:20]):
            x = adata.X[:, adata.var_names.get_loc(gene)].toarray().ravel()
            r = rankdata(x.astype(np.float64))
            sd = np.sqrt(tiecorrect(r) * n * m * (n + m + 1) / 12)
            z = (r[mask].sum() - n * (n + m + 1) / 2) / sd
            np.testing.assert_allclose(z, ranks['scores'][key][j], rtol=1e-7, atol=1e-8)
            count += 1
    print(f'独立复算通过 {count} 个 Wilcoxon 分数。{len(zero):,} 个全零基因均为零分、P = 1。')


def joint_detection(adata):
    """同一细胞中检查四个标记的共同检出情况，不按表达阈值分配细胞类型。"""
    idx = adata.var_names.get_indexer(['NKG7', 'GNLY', 'CD3D', 'CD3E'])
    assert (idx >= 0).all()
    nkg7, gnly, cd3d, cd3e = (adata.X[:, idx].toarray() > 0).T
    pair = nkg7 & gnly
    cd3 = cd3d | cd3e
    labels = adata.obs.leiden.astype(int).rename('cluster')
    counts = pd.DataFrame({
        'n_cells': np.ones(adata.n_obs, dtype=int),
        'n_cd3d_or_cd3e': cd3,
        'n_nkg7_and_gnly': pair,
        'n_pair_cd3_detected': pair & cd3,
        'n_pair_cd3_undetected': pair & ~cd3,
    }, index=adata.obs_names).groupby(labels).sum()
    assert (counts.n_pair_cd3_detected + counts.n_pair_cd3_undetected == counts.n_nkg7_and_gnly).all()
    for col in list(counts.columns)[1:]:
        counts[col[2:] + '_pct'] = 100 * counts[col] / counts.n_cells
    return counts


def marker_evidence(adata, ranks, genes):
    """逐簇提取指定基因在全基因检验中的名次、效应和检出率。"""
    genes = pd.Index(genes, name='gene').unique()
    idx = adata.var_names.get_indexer(genes)
    if (idx < 0).any():
        raise ValueError(f'未在表达矩阵中找到 {list(genes[idx < 0])}')
    # 用“簇 × 细胞”的指示矩阵做稀疏求和，仅展开所选基因的簇级统计量。
    codes, groups = pd.factorize(adata.obs.leiden.astype(int), sort=True)
    sizes = np.bincount(codes)
    member = sparse.csr_matrix((np.ones(adata.n_obs), (codes, np.arange(adata.n_obs))),
                               shape=(len(groups), adata.n_obs))
    x = adata.X[:, idx].copy()
    sums = (member @ x).toarray()
    x.data.fill(1)
    hits = (member @ x).toarray().astype(np.int64)
    means = sums / sizes[:, None]
    pct = 100 * hits / sizes[:, None]
    assert (hits <= sizes[:, None]).all()
    frames = []
    for i, k in enumerate(groups):
        key = str(k)
        pos = pd.Index(ranks['names'][key]).get_indexer(genes)
        assert (pos >= 0).all()
        n_out = adata.n_obs - sizes[i]
        out_hits = hits.sum(axis=0) - hits[i]
        other = np.flatnonzero(groups != k)
        best = other[means[other].argmax(axis=0)]
        frame = pd.DataFrame({
            'cluster': k, 'n_cells': sizes[i], 'rank': pos + 1, 'gene': genes,
            'scores': ranks['scores'][key][pos],
            'logfoldchanges': ranks['logfoldchanges'][key][pos],
            'pvals': ranks['pvals'][key][pos], 'pvals_adj': ranks['pvals_adj'][key][pos],
            'detected_in_n': hits[i], 'detected_in_pct': pct[i],
            'detected_out_n': out_hits, 'detected_out_pct': 100 * out_hits / n_out,
            'delta_pct_points': pct[i] - 100 * out_hits / n_out,
            'mean_log1p_in': means[i], 'mean_log1p_out': (sums.sum(axis=0) - sums[i]) / n_out,
            'highest_other_cluster': groups[best],
            'max_other_cluster_mean': means[best, np.arange(len(genes))],
        })
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def export_markers(adata, ranks, panel, sample_counts, small, review, tables):
    """先对每簇的全部 P 值复算 BH，再抽取 Top 20 和指定面板。"""
    top_genes = []
    for k in sample_counts.index:
        key = str(k)
        assert pd.Index(ranks['names'][key]).is_unique
        assert np.all(np.diff(ranks['scores'][key]) <= 0)
        corrected = false_discovery_control(ranks['pvals'][key], method='bh')
        np.testing.assert_allclose(corrected, ranks['pvals_adj'][key], rtol=1e-10, atol=0)
        top_genes.extend(ranks['names'][key][:20])
    evidence = marker_evidence(adata, ranks, list(panel) + top_genes)
    top = evidence.loc[evidence['rank'] <= 20].sort_values(['cluster', 'rank']).copy()
    classic = evidence.loc[evidence.gene.isin(panel)].copy()
    assert top.groupby('cluster').size().eq(20).all() and len(top) == 20 * len(sample_counts)
    assert len(classic) == len(panel) * len(sample_counts)
    for df in (top, classic):
        assert not df.duplicated(['cluster', 'gene']).any()
        assert np.isfinite(df.select_dtypes('number')).all().all()
        df['review_status'] = np.where(df.cluster.isin(small), review, '')
    # 统一使用科学计数法可读的有效数字，避免把极小的非零 P 值舍入成 0。
    top.to_csv(tables / '06_markers_top20.csv', index=False, float_format='%.12g', encoding='utf-8-sig')
    classic.to_csv(tables / '06_marker_panel.csv', index=False, float_format='%.12g', encoding='utf-8-sig')
    summary = pd.DataFrame(index=sample_counts.index.rename('cluster'))
    summary['n_cells'] = sample_counts.sum(axis=1)
    summary['n_samples'] = (sample_counts > 0).sum(axis=1)
    summary['top_sample'] = sample_counts.idxmax(axis=1)
    summary['top_sample_pct'] = 100 * sample_counts.max(axis=1) / summary.n_cells
    summary['review_status'] = np.where(summary.index.isin(small), review, '')
    summary['n_adj_lt_005'] = top.pvals_adj.lt(.05).groupby(top.cluster).sum()
    summary['top20'] = top.groupby('cluster').gene.agg(', '.join)
    summary.to_csv(tables / '06_markers_by_cluster.csv', float_format='%.6f', encoding='utf-8-sig')
    return top, classic, summary


def write_review(top, classic, summary, panels, path):
    """把数字表转换成可逐页查阅的无标签读本。"""
    lines = ['# Leiden 0.8　逐簇标记复核', '',
             '在 96,699 个细胞、29,634 个基因的 log1p 表达上做 Wilcoxon 检验。'
             '每行从左到右按分数降序排列。点击簇号可看检出细胞数、效应量和校正后 P 值。', '',
             '[经典标记检出率](#panel)　·　[Top 20 明细 CSV](06_markers_top20.csv)　·　'
             '[指定标记明细 CSV](06_marker_panel.csv)', '',
             '| 簇 | 细胞数 | 第 1–10 名 | 第 11–20 名 |', '|---:|---:|---|---|']
    for k, row in summary.iterrows():
        names = row.top20.split(', ')
        flag = ' †' if row.review_status else ''
        lines.append(f'| [{k}](#c{k}){flag} | {row.n_cells:,} | {", ".join(names[:10])} '
                     f'| {", ".join(names[10:])} |')
    counts = top.detected_in_n.eq(1).groupby(top.cluster).sum()
    sparse_note = '，'.join(f'簇 {k} 有 {n} 个' for k, n in counts.items() if n)
    lines.extend(['', '† 单样本小簇，待复核。保留全部细胞，后续大类统计排除这三簇。', '',
                  f'**仅在簇内一个细胞检出的 Top 20 基因**　{sparse_note}。小簇中极稀疏的基因即使校正后 P 值很小，'
                  '也要结合其余细胞的表达和样本来源判断，不能单靠排名命名。', '',
                  '[T/NK 相关标记的同细胞检出计数](06_t_nk_codetection.csv)中，pair 表示同时检出 NKG7 和 GNLY，'
                  'CD3 检出指 CD3D、CD3E 至少一个有表达。各百分比均以全簇为分母。', '',
                  '<a id="panel"></a>', '', '## 经典标记检出率', '',
                  '数值为簇内表达量大于零的细胞百分比。按基因纵向比较各簇。'
                  '“<0.1”表示有检出但不足 0.1%，0 表示未检出。单个基因未检出不能证明谱系阴性。'])
    pivot = classic.pivot(index='cluster', columns='gene', values='detected_in_pct')
    for title, genes in panels.items():
        lines.extend(['', f'### {title}', '', '| 簇 | ' + ' | '.join(genes) + ' |',
                      '|---:|' + '---:|' * len(genes)])
        for k, row in pivot[genes].iterrows():
            cells = ['0' if p == 0 else '<0.1' if p < .1 else f'{p:.1f}' for p in row]
            lines.append(f'| [{k}](#c{k}) | ' + ' | '.join(cells) + ' |')
    lines.extend(['', '## 逐簇证据', '',
                  '簇外检出率以其余全部细胞为分母。末列列出平均 log1p 表达最高的其他簇，'
                  '便于辨认共享标记。log₂FC 是 Scanpy 根据平均 log1p 表达计算的近似值。'
                  '校正后 P 值按簇做 BH 校正，数值下溢时用“≈0”表示。小簇尤其要检查实际检出数。'])
    for k, row in summary.iterrows():
        lines.extend(['', f'<a id="c{k}"></a>', '', f'### 簇 {k}　{row.n_cells:,} 个细胞　{row.review_status}'.rstrip(), '',
                      f'{row.n_samples} 个样本，{row.top_sample} 占比最高（{row.top_sample_pct:.1f}%）。'
                      f'前 20 中有 {row.n_adj_lt_005} 个基因校正后 P < 0.05。', '',
                      '| 排名 | 基因 | 簇内检出数 | 簇内 % | 簇外 % | log₂FC | 校正后 P | 簇内均值 | 其他最高簇（均值） |',
                      '|---:|---|---:|---:|---:|---:|---:|---:|---:|'])
        for r in top[top.cluster == k].itertuples():
            p = '≈0' if r.pvals_adj == 0 else f'{r.pvals_adj:.2e}'
            lines.append(f'| {r.rank} | {r.gene} | {r.detected_in_n:,} | {r.detected_in_pct:.2f} '
                         f'| {r.detected_out_pct:.2f} | {r.logfoldchanges:.2f} | {p} | {r.mean_log1p_in:.3f} '
                         f'| {r.highest_other_cluster}（{r.max_other_cluster_mean:.3f}） |')
    path.write_text('\n'.join(lines) + '\n', encoding='utf-8')
