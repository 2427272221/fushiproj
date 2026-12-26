"""任务 18。按原矩阵复核完整细胞映射和所有逐细胞表达，逐条比对空间图的浮点与掩码。"""
from pathlib import Path
import argparse
import json
import h5py
import pandas as pd
import numpy as np
from scipy.sparse import csr_matrix
from task18_export import ROOT, strings, TYPES, N, G


def load_single(payload):
    n = int.from_bytes(payload[:4], 'little')
    positions = np.frombuffer(payload[5:-2*n], 'u1')
    if payload[4]:
        idx = np.flatnonzero(np.unpackbits(positions, bitorder='little')[:N])
    else:
        ends = np.flatnonzero(positions < 128)
        starts = np.r_[0, ends[:-1] + 1]
        offset = np.arange(len(positions)) - np.repeat(starts, ends - starts + 1)
        parts = (positions.astype(np.int64) & 127) << (7 * offset)
        idx = np.cumsum(np.add.reduceat(parts, starts)) - 1
    assert len(idx) == n
    return idx, np.frombuffer(payload[-2*n:], '<u2')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, default=ROOT)
    p.add_argument('--out', type=Path, default=ROOT/'docs/data')
    args = p.parse_args()
    out, tab = args.out, args.source/'results/tables'
    info = json.loads((out/'atlas.json').read_bytes())
    genes = json.loads((out/'genes.json').read_bytes())
    with h5py.File(args.source/'data/processed/adata_annotated.h5ad', 'r') as f:
        # 用公布的坐标范围重建每个点，并按导出顺序核实每个位置的簇和来源。
        xy = f['obsm/X_umap'][:].astype(float)
        q = np.rint((xy - info['lo']) / info['span'] * 65535).astype(int)
        order = np.lexsort((q[:, 0], q[:, 1], q[:, 0] >> 9))
        buf = (out/'cells.bin').read_bytes()
        actual = np.frombuffer(buf[:4*N], '<u2').reshape(2,N).T
        np.testing.assert_array_equal(q[order], actual)
        packed = np.frombuffer(buf[4*N:], 'u1')
        np.testing.assert_array_equal(packed & 31, strings(f['obs/leiden'])[order].astype(int))
        np.testing.assert_array_equal(packed >> 5, strings(f['obs/Sample_Origin'])[order] != 'nLung')
        print('坐标、簇、来源逐行一致', len(order), flush=True)
        # 独立按细胞读取 X，以导出列的顺序重建稀疏真值，不读取网页统计表。
        x = f['X']
        ptr = x['indptr'][:]
        values, cols = x['data'], x['indices']
        selection = pd.Index(strings(f['var/gene_symbol'])).get_indexer(genes['symbols'][:genes['single']])
        assert selection.min() >= 0
        rows, indices, vals = [], [], []
        for start in range(0, N, 1536):
            stop = min(start+1536, N)
            a,b = ptr[start],ptr[stop]
            block = csr_matrix((values[a:b],cols[a:b],ptr[start:stop+1]-a),shape=(stop-start,G))[:,selection]
            rows.append(np.diff(block.indptr))
            indices.append(block.indices)
            vals.append(block.data)
        mat = csr_matrix((np.concatenate(vals), np.concatenate(indices), np.r_[0,np.cumsum(np.concatenate(rows))]),
                         shape=(N,len(selection)))
        del vals, rows, indices
        mat = mat[order,:].tocsc()
        mat.sort_indices()
        print('开始复核非零项', mat.nnz, flush=True)
        maximum = 0.
        for j in range(genes['single']):
            idx, quant = load_single((out/'expr'/str(j//100)/f'{j}.bin').read_bytes())
            a,b = mat.indptr[j:j+2]
            np.testing.assert_array_equal(idx, mat.indices[a:b])
            maximum = max(maximum,float(np.max(abs(quant/4096 - mat.data[a:b]))))
        assert maximum <= 1/8192
        print('逐条核对通过，最大表达误差',maximum)
    coords = pd.read_csv(tab/'11_coordinates.csv', index_col=0)
    w = pd.read_csv(tab/'11_weights_validation.csv.gz', index_col=0).loc[coords.index,TYPES]
    region = pd.read_csv(tab/'11_b_membership_validation.csv', index_col=0).query('region_id == 1')
    buf = (out/'spots.bin').read_bytes()
    n = len(coords)
    np.testing.assert_array_equal(np.frombuffer(buf,'<u2',2*n).reshape(2,n).T,
                                  coords[['pxl_col_in_fullres','pxl_row_in_fullres']])
    np.testing.assert_array_equal(np.frombuffer(buf,'<f4',16*n,4*n).reshape(16,n).T, w.to_numpy('float32'))
    np.testing.assert_array_equal(np.frombuffer(buf,'u1',n,68*n), coords.index.isin(region.index))
    print('空间坐标、权重与候选区逐点一致', n, len(region))


if __name__ == '__main__':
    main()
