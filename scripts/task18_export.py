"""任务 18。只从定版对象和汇总表导出网页所需字段，不发布细胞原始索引或样本键。"""
import argparse
import json
import re
import struct
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, vstack

N, G, K = 96699, 29634, 26
EXTRA = "FOXP3 IL2RA CTLA4 MS4A1 CD3D CD8A MARCO SFTPC".split()
PRESETS = "FOXP3 NKG7 CD79A EPCAM".split()
TYPES = "CD4_T CD8_T NK_T_mixed Treg B_lineage Macrophage Inflam_mono DC Mast Tumor_epi AT2 AT1 Airway_epi Stromal Endothelial Cycling".split()
BLOCK = 256
ROOT = Path(__file__).resolve().parents[1]


def put(path, obj):
    text = json.dumps(obj, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    # 所有 JSON 均由白名单构造，拒绝样本标识、条码和本地路径。
    if re.search(r"(?i)GSM\d{5}|LUNG_[NT]\d|EBUS_|BRONCH|[ACGT]{16}-\d|[\\/](?:Users|home)[\\/]", text):
        raise ValueError("发现不应公开的标识")
    path.write_bytes(text.encode())


def strings(group):
    if isinstance(group, h5py.Dataset):
        return group.asstr()[:]
    if "codes" in group:
        codes = group["codes"][:]
        assert codes.min() >= 0
        return strings(group["categories"])[codes]
    assert not group["mask"][:].any()
    return group["values"].asstr()[:]


def composition(tab, out):
    effects = pd.read_csv(tab / "12_broad_effects.csv")
    paired = pd.read_csv(tab / "07_paired.csv").query("level == 'broad'").set_index("clusters")
    assert len(effects) == len(paired) == 16 and paired.index.is_unique
    names, mapping, rows = [], {}, []
    for i, row in effects.iterrows():
        names.append(row.cell_type)
        for c in row.clusters.split("+"):
            assert int(c) not in mapping
            mapping[int(c)] = i
        p = paired.loc[row.clusters]
        assert p.n_normal == p.n_tumor == 10 and p.cell_type == row.cell_type
        for key in ("clr_effect", "paired_median_pp", "ci_low_pp", "ci_high_pp", "q_bh"):
            assert np.isclose(row[key], p[key], atol=1e-12)
        robust = (row.q_bh < .05 and row.clr_effect * row.A_clr_effect > 0
                  and row.clr_effect * row.B_clr_effect > 0)
        assert robust == row.robust_primary == p.robust_primary
        if robust:
            # 两侧仅保留四分位汇总；配对效应与两组中位数之差分别处理。
            def summary(arm):
                return [float(p[f"{arm}_{s}_pct"]) for s in ("q1", "median", "q3")]
            rows.append(dict(type=i, normal=summary("normal"), tumor=summary("tumor"),
                             delta=float(p.paired_median_pp), ci=[float(p.ci_low_pp), float(p.ci_high_pp)],
                             clr=float(p.clr_effect), q=float(p.q_bh), up=int(p.n_up_clr),
                             down=int(p.n_down_clr)))
    assert set(mapping) == set(range(23)) and len(rows) == 7
    put(out / "effects.json", sorted(rows, key=lambda r: -r["clr"]))
    return names, mapping


def cells(h, tab, out, names, mapping):
    labels = strings(h["obs/leiden"]).astype(int)
    origin = strings(h["obs/Sample_Origin"])
    assert set(origin) == {"nLung", "tLung", "tL/B"}
    tumor = origin != "nLung"
    assert len(labels) == N and tumor.sum() == 54711
    assert np.array_equal(labels < 23, h["obs/include_in_major_stats"][:])
    ann = pd.read_csv(tab / "06_cluster_annotations.csv").set_index("cluster")
    markers = pd.read_csv(tab / "06_markers_top20.csv").sort_values(["cluster", "rank"])
    sizes = np.bincount(labels)
    assert len(sizes) == K and sizes[23:].sum() == 104
    coverage = pd.read_csv(tab / "11_reference_coverage.csv").set_index("kind")
    for i, kind in enumerate(TYPES):
        assert sum(sizes[c] for c in mapping if mapping[c] == i) == coverage.loc[kind, "cells"]
    clusters = []
    for c, size in enumerate(sizes):
        assert ann.loc[c, "n_cells"] == size
        sub = markers[markers.cluster == c]
        assert sub["rank"].tolist() == list(range(1, 21))
        label = str(ann.loc[c, "label"]) if c < 23 else "小簇，待复核"
        if c == 5:
            label = "肿瘤上皮（工作注释）"
        clusters.append(dict(label=label, type=mapping.get(c, -1), n=int(size),
                             markers=sub.gene[:8].tolist()))
    xy = h["obsm/X_umap"][:].astype(float)
    assert xy.shape == (N, 2) and np.isfinite(xy).all()
    lo, span = xy.min(0), np.ptp(xy, axis=0)
    q = np.rint((xy - lo) / span * 65535).astype("<u2")
    assert np.max(np.abs(xy - (q / 65535. * span + lo))) < .00023
    # 按坐标分带重排，不保留矩阵的行顺序。第 6 位区分肿瘤、正常。
    order = np.lexsort((q[:, 0], q[:, 1], q[:, 0] >> 9))
    flags = (labels | (tumor.astype(int) << 5)).astype("u1")
    raw = q[order].T.tobytes() + flags[order].tobytes()
    assert len(raw) == 5 * N
    (out / "cells.bin").write_bytes(raw)
    put(out / "atlas.json", dict(n=N, lo=lo.tolist(), span=span.tolist(),
                                types=names, clusters=clusters, tumor=int(tumor.sum())))
    return labels, sizes, np.argsort(order), markers


def spatial(tab, out):
    coords = pd.read_csv(tab / "11_coordinates.csv", index_col="spot_id")
    weights = pd.read_csv(tab / "11_weights_validation.csv.gz", index_col=0)
    members = pd.read_csv(tab / "11_b_membership_validation.csv", index_col="spot_id")
    assert coords.index.is_unique and weights.index.is_unique and members.index.is_unique
    assert len(coords) == 3858 and set(coords.index) == set(weights.index)
    assert weights.columns.tolist() == TYPES and len(members) == 386
    w = weights.loc[coords.index].to_numpy()
    assert np.isfinite(w).all() and w.min() > 0
    np.testing.assert_allclose(w.sum(1), 1., rtol=0, atol=1e-10)
    assert set(coords.index[w[:, 4] >= np.quantile(w[:, 4], .9)]) == set(members.index)
    tls = coords.index.isin(members.index[members.region_id == 1])
    assert tls.sum() == 142
    xy = coords[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy()
    assert (xy >= 0).all() and xy.max() < 65536 and np.array_equal(xy, np.rint(xy))
    # 保留小权重，避免低丰度细胞在定点量化后出现人工零值。
    raw = xy.T.astype("<u2").tobytes() + w.T.astype("<f4").tobytes() + tls.astype("u1").tobytes()
    assert len(raw) == 69 * len(coords)
    (out / "spots.bin").write_bytes(raw)


def pack_gene(idx, val):
    # 稀疏表达使用相邻位置差，稠密基因改用位图。零值隐含，正值按 1/4096 量化。
    n = len(idx)
    gaps = np.diff(idx, prepend=-1)
    assert n > 0 and gaps.min() > 0
    width = 1 + (gaps >= 128).astype(int) + (gaps >= 16384).astype(int)
    bitmap = width.sum() >= (N + 7) // 8
    if bitmap:
        mask = np.zeros(N, "u1")
        mask[idx] = 1
        pos = np.packbits(mask, bitorder="little")
    else:
        ends = np.cumsum(width)
        pos = np.empty(ends[-1], "u1")
        for i in range(width.max()):
            keep = width > i
            v = gaps[keep] >> (7 * i)
            pos[(ends - width)[keep] + i] = (v & 127) | ((v >= 128) << 7)
    quant = np.rint(val.astype(float) * 4096)
    assert quant.min() >= 1 and quant.max() <= 65535
    return struct.pack("<IB", n, int(bitmap)) + pos.tobytes() + quant.astype("<u2").tobytes()


def expression(h, tab, out, labels, sizes, new_index, markers):
    var = h["var"]
    symbols = pd.Index(strings(var["gene_symbol"]))
    assert len(symbols) == G and symbols.str.upper().is_unique
    hvg = var["highly_variable_2000"][:].astype(bool)
    ranked = np.argsort(var["highly_variable_rank_2000"][:])[:2000]
    assert hvg.sum() == 2000 and hvg[ranked].all()
    core = list(symbols[ranked])
    top = pd.read_csv(tab / "03_hvg_top20.csv").query("n_top_genes == 2000")
    assert top.gene.tolist() == core[:20]
    extras = [x for x in EXTRA if x not in core]
    single = core + extras
    assert set(PRESETS).issubset(single) and set(single).issubset(symbols)
    genes = single + sorted(set(symbols) - set(single))
    print("增补", extras, "复用", [x for x in EXTRA if x in core], flush=True)
    # 分块扫描归一化矩阵，同步累计每簇的阳性数和含零总和。只对入选列转换稀疏布局。
    x = h["X"]
    assert x.attrs["encoding-type"] == "csr_matrix" and tuple(x.attrs["shape"]) == (N, G)
    ptr = x["indptr"][:]
    values, columns = x["data"], x["indices"]
    take = symbols.get_indexer(genes)
    assert take.min() == 0
    blocks = []
    count = np.zeros(G * K, dtype=np.int64)
    sums = np.zeros(G * K, dtype=float)
    for start in range(0, N, 1536):
        end = min(start + 1536, N)
        a, b = ptr[start], ptr[end]
        p = ptr[start:end+1] - a
        part = csr_matrix((values[a:b], columns[a:b], p), shape=(end-start, G))
        assert part.has_canonical_format and part.data.min() > 0 and part.data.max() < 10
        flat = part.indices * K + np.repeat(labels[start:end], np.diff(p))
        count += np.bincount(flat, minlength=G*K)
        sums += np.bincount(flat, weights=part.data, minlength=G*K)
        blocks.append(part[:, take[:len(single)]])
        if start % (1536*10) == 0:
            print("已读取行数", end, flush=True)
    count = count.reshape(G, K)
    np.testing.assert_array_equal(count.sum(1), np.diff(h["layers/counts/indptr"][:]))
    assert np.all(count <= sizes)
    det = count[take].astype("<u2")
    mean = (sums.reshape(G, K)[take] / sizes).astype("<f4")
    selected = vstack(blocks, format="csr")
    blocks.clear()
    mat = selected.tocsc()
    del selected
    print("非零表达", ptr[-1], flush=True)
    paths = [out / "expr" / str(i) for i in range((len(single) + 99) // 100)]
    for folder in paths:
        folder.mkdir(parents=True, exist_ok=True)
    total_nnz = 0
    for i in range(len(single)):
        a, b = mat.indptr[i:i+2]
        idx, val = mat.indices[a:b], mat.data[a:b]
        cells = new_index[idx]
        s = cells.argsort()
        payload = pack_gene(cells[s], val[s])
        (paths[i // 100] / f"{i}.bin").write_bytes(payload)
        total_nnz += len(cells)
    assert det.sum() == ptr[-1] and total_nnz == det[:len(single)].sum()
    lookup = {gene: i for i, gene in enumerate(genes)}
    for row in markers.itertuples():
        i, c = lookup[row.gene], row.cluster
        assert det[i, c] == row.detected_in_n
        np.testing.assert_allclose(mean[i, c], row.mean_log1p_in, rtol=2e-5, atol=1e-6)
    folder = out / "stats"
    folder.mkdir(exist_ok=True)
    for i in range(0, G, BLOCK):
        chunk = slice(i, i + BLOCK)
        (folder / f"{i // BLOCK}.bin").write_bytes(det[chunk].tobytes() + mean[chunk].tobytes())
    put(out / "genes.json", dict(symbols=genes, hvg=len(core), single=len(single),
                                 added=extras, reused=[x for x in EXTRA if x in core],
                                 presets=PRESETS, block=BLOCK))
    print("逐细胞基因", len(single), "非零条目", total_nnz, "簇级", G, "核对标记", len(markers))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=ROOT, help="含本地矩阵与任务 7 汇总表的项目目录")
    parser.add_argument("--out", type=Path, default=ROOT / "docs/data")
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    tab = args.source / "results/tables"
    names, mapping = composition(tab, out)
    spatial(tab, out)
    with h5py.File(args.source / "data/processed/adata_annotated.h5ad", "r") as h:
        expression(h, tab, out, *cells(h, tab, out, names, mapping))
    files = [p for p in out.rglob("*") if p.is_file()]
    for name in sorted({p.relative_to(out).parts[0] for p in files}):
        sizes = [p.stat().st_size for p in files if p.relative_to(out).parts[0] == name]
        print(name, "文件数", len(sizes), "字节", sum(sizes), "最大文件", max(sizes))
    print("合计字节", sum(p.stat().st_size for p in files))


if __name__ == "__main__":
    main()
