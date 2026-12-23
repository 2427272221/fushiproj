"""Stream a wide gzip count table into a sparse cell-by-gene CSC matrix."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
import shutil
import time

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument('--project-root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--force', action='store_true')
    args = parser.parse_args()
    project = args.project_root
    output = args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists() and not args.force:
        cached = ad.read_h5ad(output, backed='r')
        try:
            assert cached.shape == (100217, 29634), cached.shape
            print(f'已验证并复用原始计数缓存: {output}', flush=True)
        finally:
            cached.file.close()
        return

    raw = project / 'data/raw'
    annotation_path = raw / 'GSE131907_Lung_Cancer_cell_annotation.txt.gz'
    matrix_path = raw / 'GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz'
    annotation = pd.read_csv(annotation_path, sep='\t', compression='gzip')
    subset = annotation.loc[
        annotation['Sample_Origin'].isin(['tLung', 'tL/B', 'nLung'])
    ].copy()
    subset['Index'] = subset['Index'].astype(str)
    selected_cells = subset['Index'].tolist()
    assert len(selected_cells) == 100217
    assert len(set(selected_cells)) == 100217
    assert subset['Sample'].nunique() == 26

    started = time.time()
    with gzip.open(matrix_path, 'rt', encoding='utf-8', newline='') as handle:
        header = handle.readline().rstrip('\r\n').split('\t')
        matrix_cells = header[1:]
        assert len(header) == 208507, len(header)
        assert len(matrix_cells) == 208506
        assert len(set(matrix_cells)) == 208506
        position_by_cell = {cell: pos for pos, cell in enumerate(matrix_cells)}
        missing = [cell for cell in selected_cells if cell not in position_by_cell]
        assert not missing, f'矩阵表头缺少目标细胞，例如 {missing[:5]}'
        selected_positions = np.asarray(
            [position_by_cell[cell] for cell in selected_cells], dtype=np.int64
        )
        assert selected_positions.size == 100217

        data_path = output.with_suffix('.data.bin')
        indices_path = output.with_suffix('.indices.bin')
        genes_path = output.with_suffix('.genes.txt')
        indptr = np.empty(29635, dtype=np.int64)
        indptr[0] = 0
        nnz = 0
        total_umi = 0
        gene_count = 0

        with (
            data_path.open('wb') as data_file,
            indices_path.open('wb') as indices_file,
            genes_path.open('w', encoding='utf-8', newline='\n') as genes_file,
        ):
            for line_number, line in enumerate(handle, start=1):
                line = line.rstrip('\r\n')
                gene_name, count_text = line.split('\t', 1)
                counts = np.fromstring(count_text, dtype=np.int32, sep='\t')
                if counts.size != 208506:
                    raise ValueError(
                        f'{gene_name} 的计数列数为 {counts.size}，预期 208506'
                    )
                selected_counts = counts[selected_positions]
                if np.any(selected_counts < 0):
                    raise ValueError(f'{gene_name} 含负 UMI 计数')
                nonzero_rows = np.flatnonzero(selected_counts).astype(np.int32, copy=False)
                nonzero_values = selected_counts[nonzero_rows]
                nonzero_rows.tofile(indices_file)
                nonzero_values.tofile(data_file)
                genes_file.write(gene_name + '\n')
                nnz += int(nonzero_rows.size)
                total_umi += int(selected_counts.sum(dtype=np.int64))
                gene_count += 1
                if gene_count >= indptr.size:
                    raise ValueError('数据中的基因行数超过预期 29634')
                indptr[gene_count] = nnz
                if gene_count % 1000 == 0:
                    print(
                        f'已读取 {gene_count:,}/29,634 个基因，当前 nnz={nnz:,}',
                        flush=True,
                    )

    if gene_count != 29634:
        raise ValueError(f'基因行数为 {gene_count}，预期 29634')
    gene_names = genes_path.read_text(encoding='utf-8').splitlines()
    assert len(gene_names) == 29634
    assert len(set(gene_names)) == 29634

    data = np.fromfile(data_path, dtype=np.int32)
    indices = np.fromfile(indices_path, dtype=np.int32)
    assert data.size == nnz
    assert indices.size == nnz
    X = sparse.csc_matrix(
        (data, indices, indptr), shape=(100217, 29634), copy=False
    )
    assert sparse.issparse(X)
    assert X.nnz == nnz
    assert int(X.sum(dtype=np.int64)) == total_umi

    obs = subset.set_index('Index').reindex(selected_cells)
    var = pd.DataFrame(index=pd.Index(gene_names, name='gene_symbol'))
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.uns['source_matrix'] = matrix_path.name
    adata.uns['source_annotation'] = annotation_path.name
    adata.uns['matrix_orientation_before_transpose'] = 'genes_by_cells'
    adata.uns['matrix_orientation_after_transpose'] = 'cells_by_genes'
    adata.uns['included_sample_origins'] = ['tLung', 'tL/B', 'nLung']
    adata.write_h5ad(output, compression='gzip')

    for temporary_path in (data_path, indices_path, genes_path):
        temporary_path.unlink(missing_ok=True)
    print(f'AnnData shape: {adata.shape}')
    print(f'X type: {type(adata.X).__name__}; dtype: {adata.X.dtype}')
    print(f'X nnz: {adata.X.nnz:,}; total UMI: {total_umi:,}')
    print(f'raw cache: {output}')
    print(f'elapsed seconds: {time.time() - started:.1f}')


if __name__ == '__main__':
    main()
