"""任务 13A。按任务 11 固定的 B 谱系连通区汇总实测空间信号，不重新训练。"""
import argparse
import hashlib
import json

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.stats import false_discovery_control, mannwhitneyu

from spatial_neighbors import clusters, graph
from spatial_preflight import RAW, TAB
from spatial_validation import read_weights


GENES = ["CXCL13", "CD79A", "MS4A1", "CD3D", "CD8A", "FOXP3"]
SIZES = {"validation": 142, "full": 141}
MARKERS = TAB / "13_tls_markers.csv"
CONTEXT = TAB / "13_tls_context.csv"


def regions(coords, adj):
    """从权重复算六邻接最大分量，并逐点比对既有区域名单。"""
    assert coords.index.is_unique and len(coords) == 3858 and adj.nnz == 2 * 11243
    masks = {}
    for stage, expected in SIZES.items():
        w = read_weights(stage).loc[coords.index, "B_lineage"]
        high = (w >= w.quantile(.9)).to_numpy()
        ids, sizes, _ = clusters(adj, high)
        saved = pd.read_csv(TAB / f"11_b_membership_{stage}.csv", index_col="spot_id")
        assert high.sum() == len(saved) == 386 and saved.index.is_unique
        assert set(coords.index[high]) == set(saved.index)
        assert sizes[0] == expected and sizes[1] < expected
        masks[stage] = ids == 1
        assert set(coords.index[ids == 1]) == set(saved.index[saved.region_id == 1])
    common = (masks["validation"] & masks["full"]).sum()
    union = (masks["validation"] | masks["full"]).sum()
    assert (common, union) == (137, 146)
    print("区域复算通过，验证 / 全量 / 交集 / 并集", *SIZES.values(), common, union)
    return masks


def measured(coords, split):
    """从 10x 过滤矩阵取实测 UMI，按实际阵列坐标对齐，重复符号相加。"""
    path = RAW / "filtered_feature_bc_matrix.h5"
    info = json.loads((TAB / "11_preflight.json").read_text(encoding="utf8"))
    assert hashlib.sha256(path.read_bytes()).hexdigest() == info["files_sha256"][path.name]
    with h5py.File(path, "r") as handle:
        mat = handle["matrix"]
        names = pd.Index(mat["features/name"].asstr()[:])
        barcodes = pd.Index(mat["barcodes"].asstr()[:])
        x = sparse.csc_matrix((mat["data"][:], mat["indices"][:], mat["indptr"][:]),
                              shape=tuple(mat["shape"][:])).T
    pos = pd.read_csv(RAW / "spatial/tissue_positions.csv", index_col="barcode")
    tissue = pos.loc[pos.in_tissue == 1]
    assert tissue.index.is_unique and barcodes.is_unique and set(tissue.index) == set(barcodes)
    keys = ["array_row", "array_col"]
    index = pd.MultiIndex.from_frame(tissue.loc[barcodes, keys])
    order = index.get_indexer(pd.MultiIndex.from_frame(coords[keys]))
    np.testing.assert_array_equal(np.sort(order), np.arange(len(coords)))
    np.testing.assert_array_equal(tissue.loc[barcodes[order], coords.columns], coords)

    # 两种边界均沿用任务 11 验证训练基因总量作深度分母，避免更换分母影响比较。
    train = split.index[split.role == "train"]
    assert len(train) == 9809 and set(train).issubset(names)
    selectors = np.column_stack([names == g for g in GENES] + [names.isin(train)])
    values = (x @ selectors.astype(np.int64))[order]
    depth = values[:, -1]
    counts = pd.DataFrame(values[:, :-1], index=coords.index, columns=GENES)
    assert (depth > 0).all() and (counts >= 0).all().all()
    print("全片实测 UMI 与检出点数\n", pd.DataFrame({
        "UMI": counts.sum(), "阳性": (counts > 0).sum()}))
    return counts, depth


def compare(stage, mask, counts, depth, split):
    """单张切片内两类终点共计 12 次双侧检验，P 和 BH 值仅作探索。"""
    rows = []
    for gene in GENES:
        raw = counts[gene].to_numpy()
        role = split.loc[gene, "role"] if stage == "validation" else "train"
        row = dict(stage=stage, gene=gene, fit_role=role)
        expr = 1e4 * raw / depth
        for side, sel in (("in", mask), ("out", ~mask)):
            row[f"n_{side}"] = int(sel.sum())
            row[f"positive_{side}"] = int((raw[sel] > 0).sum())
            row[f"fraction_{side}"] = (raw[sel] > 0).mean()
            row[f"umi_{side}"] = int(raw[sel].sum())
            row[f"mean_per10k_{side}"] = expr[sel].mean()
            row[f"median_per10k_{side}"] = np.median(expr[sel])
        for key, x in (("detection", (raw > 0).astype(int)), ("per10k", expr)):
            test = mannwhitneyu(x[mask], x[~mask], alternative="two-sided",
                                method="asymptotic", use_continuity=True)
            row[f"u_{key}"] = test.statistic
            row[f"p_{key}"] = test.pvalue
        rows.append(row)
    frame = pd.DataFrame(rows)
    p = frame[["p_detection", "p_per10k"]].to_numpy()
    frame[["q_detection", "q_per10k"]] = false_discovery_control(p.ravel(), method="bh").reshape(p.shape)
    return frame


def context(stage, mask, counts, depth, adj):
    """同点共检只表示混合 spot 的信号共现，CD3D 连通分量不能代替病理 T 区。"""
    b = (counts.CD79A.to_numpy() > 0) | (counts.MS4A1.to_numpy() > 0)
    t = counts.CD3D.to_numpy() > 0
    cx = counts.CXCL13.to_numpy() > 0
    for side, sel in (("in", mask), ("out", ~mask)):
        block = adj[sel & t][:, sel & t]
        _, labels = connected_components(block, directed=False)
        yield dict(stage=stage, side=side, n=int(sel.sum()), median_training_umi=np.median(depth[sel]),
                   b_any=int((sel & b).sum()), cd3d=int((sel & t).sum()),
                   b_and_cd3d=int((sel & b & t).sum()), b_and_cxcl13=int((sel & b & cx).sum()),
                   b_and_cd3d_and_cxcl13=int((sel & b & t & cx).sum()),
                   cd3d_largest_component=int(np.bincount(labels).max(initial=0)))


def verify(markers, ctx, split):
    """无需原始矩阵复核区域大小、全片汇总、阳性比例、二值 U 和多重检验。"""
    totals = pd.read_csv(TAB / "11_gene_intersection.csv.gz", index_col="gene").loc[GENES]
    assert len(markers) == 12 and len(ctx) == 4
    for stage, size in SIZES.items():
        m = markers.loc[markers.stage == stage].set_index("gene")
        c = ctx.loc[ctx.stage == stage].set_index("side")
        assert list(m.index) == GENES and list(c.index) == ["in", "out"]
        roles = split.loc[GENES, "role"] if stage == "validation" else ["train"] * 6
        np.testing.assert_array_equal(m.fit_role, roles)
        np.testing.assert_array_equal(m.positive_in + m.positive_out, totals.spatial_cells_detected)
        np.testing.assert_array_equal(m.umi_in + m.umi_out, totals.spatial_umi)
        ref = pd.read_csv(TAB / f"11_b_regions_{stage}.csv", index_col="region_id").loc[1]
        assert c.loc["in", "median_training_umi"] == ref.median_training_umi
        for side, n in (("in", size), ("out", 3858 - size)):
            assert c.at[side, "n"] == n and (m[f"n_{side}"] == n).all()
            np.testing.assert_allclose(m[f"positive_{side}"] / n, m[f"fraction_{side}"], rtol=1e-10)
            assert c.at[side, "cd3d"] == m.at["CD3D", f"positive_{side}"]
            assert c.at[side, "cd3d_largest_component"] <= c.at[side, "cd3d"]
            assert c.at[side, "b_and_cd3d_and_cxcl13"] <= min(c.at[side, "b_and_cd3d"],
                    c.at[side, "b_and_cxcl13"], m.at["CXCL13", f"positive_{side}"])
        for g in ("CD79A", "MS4A1"):
            assert m.at[g, "positive_in"] == ref[g + "_positive"]
            np.testing.assert_allclose(m.at[g, "fraction_out"], ref[g + "_rest_fraction"])
        u = (m.n_in * m.n_out + m.positive_in * m.n_out - m.positive_out * m.n_in) / 2
        np.testing.assert_array_equal(m.u_detection, u)
        # 只凭汇总计数还原二值向量，独立复算检出率检验。连续表达秩仍需原矩阵。
        for row in m.itertuples():
            inside = np.arange(row.n_in) < row.positive_in
            outside = np.arange(row.n_out) < row.positive_out
            test = mannwhitneyu(inside.astype(int), outside.astype(int), alternative="two-sided",
                                method="asymptotic", use_continuity=True)
            np.testing.assert_allclose(test.pvalue, row.p_detection, rtol=1e-10, atol=0)
        p = m[["p_detection", "p_per10k"]].to_numpy()
        q = false_discovery_control(p.ravel(), method="bh").reshape(p.shape)
        np.testing.assert_allclose(m[["q_detection", "q_per10k"]], q, rtol=1e-10, atol=0)
    print("任务 13A 汇总复核通过。以下为切片内探索结果，不作患者层面推断。")
    print(markers[["stage", "gene", "fit_role", "positive_in", "positive_out", "fraction_in",
                   "fraction_out", "mean_per10k_in", "mean_per10k_out", "q_detection", "q_per10k"]]
          .to_string(index=False, float_format=lambda x: f"{x:.6g}"))
    print(ctx.to_string(index=False))


def plot_region(coords, mask, counts, table, ctx):
    """用切片实际像素坐标画同一视野的四张图，只导出图与汇总。"""
    from task13_plot import Canvas, INK, LABEL, LINE, JADE, RED, VIOLET
    c = Canvas(950)
    c.title("13A   /   空间复核", "B 谱系信号成片聚集，尚不能确认成熟 TLS",
            "肺鳞癌 Visium 单切片    /    验证模型最大 B 谱系连通区 142 个点，区外 3,716 个点")
    xy = coords[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy()[mask]
    delta = xy - (xy.min(axis=0) + xy.max(axis=0)) / 2
    xy = delta * (270 / np.ptp(xy, axis=0).max())
    b = (counts.CD79A.gt(0) | counts.MS4A1.gt(0)).to_numpy()[mask]
    t, cx = [counts[g].gt(0).to_numpy()[mask] for g in ("CD3D", "CXCL13")]
    row = ctx.loc[(ctx.stage == "validation") & (ctx.side == "in")].iloc[0]
    combos = [b, t, cx, b & t & cx]
    assert [int(a.sum()) for a in combos] == [row.b_any, row.cd3d, 36, row.b_and_cd3d_and_cxcl13]
    for i, (key, yes, color) in enumerate(zip(["CD79A 或 MS4A1", "CD3D", "CXCL13", "三者同点检出"],
                                               combos, [JADE, INK, RED, VIOLET])):
        x = 242 + 372*i
        c.text(x, 169, f"{key}    {yes.sum()}/142", 22, color, True, "center")
        if i:
            c.line(x-186, 201, x-186, 476)
        c.ax.scatter(x+xy[:, 0], 342+xy[:, 1], s=15, linewidths=0,
                     c=np.where(yes, color, "#D7E2E6"))
    c.line(56, 505, 1544, 505)
    c.text(68, 540, "实测基因", 20, INK, True)
    for x, title in [(420, "检出率（区内 / 区外）"), (785, "检出 q"),
                     (1080, "平均表达（区内 / 区外）"), (1498, "表达 q")]:
        c.text(x, 540, title, 20, INK, True, "right" if x in (785,1498) else "center")
    for i, a in enumerate(table[table.stage == "validation"].itertuples()):
        y = 585 + 39*i
        if i % 2 == 0:
            c.box(56, y-19, 1488, 38)
        c.text(68, y, a.gene, 20, INK, True)
        for x, left, right, q, loc, fmt in [
                (420, a.fraction_in, a.fraction_out, a.q_detection, 785, ".1%"),
                (1080, a.mean_per10k_in, a.mean_per10k_out, a.q_per10k, 1498, ".3f")]:
            c.text(x-16, y, format(left, fmt), 20, JADE, True, "right")
            c.text(x, y, "/", 18, LABEL, False, "center")
            c.text(x+16, y, format(right, fmt), 20, LABEL)
            c.text(loc, y, f"{q:.3g}", 20, INK if q < .05 else LABEL, q < .05, "right")
    c.line(56, 821, 1544, 821)
    c.text(58, 859, "每点对应同一切片位置，灰点表示未检出。表达按每万训练基因 UMI 归一化，均值含零。粗体 q < 0.05。", 20, LABEL)
    c.text(58, 899, "双侧 Mann–Whitney 检验，模型内 12 项一起做 BH 校正。相邻点存在空间相关，同点信号不能确定细胞来源或滤泡分区。", 20, LABEL)
    c.save("tls_region")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true", help="只读复核已发布汇总，无需原始矩阵")
    parser.add_argument("--plot-only", action="store_true", help="只画实测点位图，不改动汇总")
    args = parser.parse_args()
    coords = pd.read_csv(TAB / "11_coordinates.csv", index_col="spot_id")
    adj, _ = graph(coords)
    masks = regions(coords, adj)
    split = pd.read_csv(TAB / "11_gene_split.csv.gz", index_col="gene", keep_default_na=False)
    if args.plot_only and args.check_only:
        parser.error("只读复核和绘图应分别运行")
    if not args.check_only:
        counts, depth = measured(coords, split)
    if args.plot_only:
        plot_region(coords, masks["validation"], counts, pd.read_csv(MARKERS), pd.read_csv(CONTEXT))
        return
    if not args.check_only:
        markers = pd.concat([compare(k, mask, counts, depth, split) for k, mask in masks.items()])
        ctx = pd.DataFrame(row for k, mask in masks.items() for row in context(k, mask, counts, depth, adj))
        markers.to_csv(MARKERS, index=False, float_format="%.14g")
        ctx.to_csv(CONTEXT, index=False, float_format="%.14g")
    verify(pd.read_csv(MARKERS), pd.read_csv(CONTEXT), split)


if __name__ == "__main__":
    main()
