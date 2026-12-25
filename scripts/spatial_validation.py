"""任务 11。只用独立验证模型评估留出基因。全量模型仅供稳定性核查。"""
import json
import numpy as np
import pandas as pd
import anndata as ad
from scipy.stats import rankdata, spearmanr, pearsonr
from spatial_preflight import TAB, LOCAL, TYPES

CLASSES = list(TYPES)


def save(df, name, index=False):
    df.to_csv(TAB / f"11_{name}", index=index, float_format="%.10g",
              compression={"method": "gzip", "mtime": 0} if name.endswith(".gz") else None)


def write_json(obj, name):
    (TAB / f"11_{name}.json").write_text(
        json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf8")


def read_weights(stage):
    w = pd.read_csv(TAB / f"11_weights_{stage}.csv.gz", index_col=0)
    assert w.shape == (3858, 16) and w.index.is_unique and list(w) == CLASSES
    assert np.isfinite(w.values).all() and w.min().min() > 0
    np.testing.assert_allclose(w.sum(axis=1), 1, rtol=0, atol=1e-10)
    return w


def corr(x, y, ranks=False):
    """列对应同一基因，秩相关采用平均秩处理零值并列。"""
    if ranks:
        x, y = rankdata(x, axis=0), rankdata(y, axis=0)
    x, y = x - x.mean(0), y - y.mean(0)
    denom = np.linalg.norm(x, axis=0) * np.linalg.norm(y, axis=0)
    assert (denom > 0).all()
    return (x * y).sum(0) / denom


def inspect_fit(stage, a, totals, n, parts, coords):
    w = read_weights(stage)
    trained = parts.index[parts.role.eq("train")] if stage == "validation" else parts.index
    with np.load(LOCAL / f"{stage}_mapping.npz", allow_pickle=False) as z:
        m, prior = z["M"], z["prior"]
        np.testing.assert_array_equal(z["genes"], trained)
        np.testing.assert_array_equal(z["ids"], coords.index)
        assert w.index.equals(coords.index)
        np.testing.assert_allclose(prior, n / n.sum())
    assert m.shape == (3858, 16) and np.min(m) >= 0
    np.testing.assert_allclose(m.sum(0), 1, atol=1e-5)
    mass = m @ prior
    np.testing.assert_allclose(w, (m * prior) / mass[:, None], rtol=1e-10)
    # 直接按 spot × 基因逐块重算更新后的原目标，独立于训练时的矩阵乘法改写。
    spatial = a[:, trained].X.tocsc()
    depth = np.asarray(spatial.sum(1)).ravel().astype(float)
    target = depth / depth.sum()
    assert depth.min() > 0
    kl = np.sum(target * np.log(target / mass))
    scores = []
    ref = totals.loc[trained].to_numpy()
    for j in range(0, len(trained), 384):
        y = spatial[:, j:j+384].toarray().astype(float)
        pred = m @ ref[j:j+384].T
        scores.extend(((pred * y).sum(0) / (np.linalg.norm(pred, axis=0) *
                                            np.linalg.norm(y, axis=0))).tolist())
    loss = float(kl - np.mean(scores))
    info = json.loads((TAB / f"11_tangram_{stage}.json").read_text())
    error = float(abs(loss - info["last_loss"]))
    # 日志在第 1000 次 Adam 更新之前取值，导出权重在该更新之后。
    assert error < 1e-5
    audit = dict(post_update_loss=loss, delta_last_logged=error, post_update_kl=float(kl),
                 post_update_cosine=float(np.mean(scores)), min_weight=float(w.min().min()),
                 row_error_csv=float(abs(w.sum(axis=1)-1).max()))
    print(stage, "导出权重及原始目标复算通过", audit, flush=True)
    return w, m, depth, audit


def main():
    a = ad.read_h5ad(LOCAL / "spatial_benchmark.h5ad")
    parts = pd.read_csv(TAB / "11_gene_split.csv.gz", index_col=0, keep_default_na=False)
    coords = pd.read_csv(TAB / "11_coordinates.csv", index_col=0)
    np.testing.assert_array_equal(a.obs[coords.columns].values, coords.values)
    means = pd.read_csv(LOCAL / "benchmark_mean_signatures.csv.gz", index_col=0)
    n = pd.read_csv(TAB / "11_reference_coverage.csv", index_col=0).cells
    assert parts.index.equals(a.var_names) and means.index.equals(parts.index)
    assert list(n.index) == list(means) == CLASSES
    assert parts.role.value_counts().to_dict() == dict(train=9809, random=1731, marker=30)
    total = means.mul(n, axis=1).round()
    full, _, _, qa1 = inspect_fit("full", a, total, n, parts, coords)
    val, m, depth, qa2 = inspect_fit("validation", a, total, n, parts, coords)
    held = parts.loc[parts.role != "train"].copy()
    # 一条预测路径为原始映射 × 参考类总量，另一条为相对权重 × 类均值。
    # 同一 spot 上只相差该点的总映射质量 × 参考总细胞数。
    y = a[:, held.index].X.toarray().astype(float)
    pred = m @ total.loc[held.index].to_numpy().T
    mix = val.to_numpy() @ means.loc[held.index].to_numpy().T
    np.testing.assert_allclose(pred, mix * (m @ n.to_numpy())[:, None], rtol=1e-9, atol=1e-9)
    # 两边都除以各自训练基因的总量。基线仅用实测训练基因深度，不看留出部分。
    pred_depth = m @ total.loc[parts.role == "train"].sum().values
    yn = 1e4 * y / depth[:, None]
    pn = 1e4 * pred / pred_depth[:, None]
    held["detected_spots"] = (y > 0).sum(0)
    held["umi"] = y.sum(0).astype(int)
    for name, x, z in (("raw", pred, y), ("depth_only", depth[:, None], y),
                       ("per10k", pn, yn), ("mix", mix, yn)):
        held[f"{name}_spearman"] = corr(x, z, True)
        held[f"{name}_pearson"] = corr(x, z)
    held["delta_raw_vs_depth"] = held.raw_spearman - held.depth_only_spearman
    held["type_spearman"] = np.nan
    selected = pd.DataFrame({"training_umi": depth.astype(int)}, index=val.index)
    for gene, row in held.query("role == 'marker'").iterrows():
        j = held.index.get_loc(gene)
        held.loc[gene, "type_spearman"] = spearmanr(val[row.marker_for], yn[:, j]).statistic
        selected[f"{gene}_obs"] = yn[:, j]
        selected[f"{gene}_pred"] = pn[:, j]
        for tag, x, z in (("raw", pred, y), ("per10k", pn, yn)):
            assert abs(row[tag+"_spearman"] - spearmanr(x[:, j], z[:, j]).statistic) < 1e-10
            assert abs(row[tag+"_pearson"] - pearsonr(x[:, j], z[:, j]).statistic) < 1e-10
    assert np.isfinite(held.drop(columns=["role", "marker_for", "type_spearman"]).values).all()
    save(held, "heldout_genes.csv.gz", True)
    save(held.query("role == 'marker'"), "heldout_markers.csv", True)
    # 逐 spot 的表达面板仅留在本地，制图用。公共表只发布逐基因统计。
    selected.to_csv(LOCAL / "marker_maps.csv.gz", float_format="%.12g")
    random = held.query("role=='random'")
    metrics = [x for x in held if x.endswith(("_spearman", "_pearson")) and x != "type_spearman"]
    summary = []
    for group, block in [("all_random", random), ("detected_lt_10pct", random[random.detected_spots < .1*len(val)]),
                         ("detected_ge_10pct", random[random.detected_spots >= .1*len(val)])]:
        for col in metrics+["delta_raw_vs_depth"]:
            q = block[col].quantile([0,.05,.25,.5,.75,.95,1])
            summary.append([group, col, len(block), *q, int((block[col] > 0).sum())])
    summary = pd.DataFrame(summary, columns=["group","metric","n","min","p05","q25","median","q75","p95","max","positive"])
    save(summary, "heldout_summary.csv")
    stability = pd.DataFrame({"full_vs_validation_spearman": full.corrwith(val, method="spearman"),
                              "ref_prior": n/n.sum(), "full_q50": full.median(), "full_q90": full.quantile(.90),
                              "full_q99": full.quantile(.99), "full_max": full.max(),
                              "validation_vs_depth": val.apply(lambda s: spearmanr(s, depth).statistic)})
    save(stability.rename_axis("kind"), "type_stability.csv", True)
    write_json(dict(full=qa1, validation=qa2, heldout=len(held), random=len(random),
                    markers=len(held)-len(random), train_depth_min=int(depth.min())), "fit_checks")
    print(summary.query("group=='all_random'").round(4).to_string(index=False))
    print(held.query("role=='marker'")[["marker_for","detected_spots","raw_spearman","depth_only_spearman",
          "per10k_spearman","type_spearman"]].round(4).to_string())
    print("全量与验证权重相关范围", stability.full_vs_validation_spearman.agg(["min","max"]).to_dict())


if __name__ == "__main__":
    main()
