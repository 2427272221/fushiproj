"""任务 16C。按重聚类结果整簇对齐定版大类，重算组成和单簇混合特征。"""
from argparse import ArgumentParser
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from task14_replication import exact_p

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
RUNS = ROOT / "tmp/task16b"
SETTINGS = {
    "baseline": (30, .8, 3000), "pc20": (20, .8, 3000), "pc50": (50, .8, 3000),
    "res06": (30, .6, 3000), "res10": (30, 1., 3000), "hvg2000": (30, .8, 2000),
}


def source():
    # 保留任务 7 的细胞纳入范围。混合性单独用完整新簇，不只查原簇 3 的交集。
    ref = pd.read_csv(TABLES / "12_broad_effects.csv", dtype={"clusters": str})
    lookup = np.full(26, -1, dtype=int)
    for i, row in ref.iterrows():
        ids = [int(k) for k in row.clusters.split("+")]
        assert max(ids) < 23 and (lookup[ids] == -1).all()
        lookup[ids] = i
    assert (lookup[:23] >= 0).all() and len(ref) == 16 and ref.robust_primary.sum() == 7
    with h5py.File(ROOT / "data/processed/adata_annotated.h5ad", "r") as h:
        # AnnData 的索引可能是分组存储的字符串。沿用构图时的解码方式，逐细胞比对顺序。
        cols = ["Sample", "Sample_Origin", "leiden", "Cell_type", "include_in_major_stats"]
        data = ad.io.read_elem(h["obs"])[cols].copy()
        names = data.index.to_numpy(dtype=str)
        data["ref"] = lookup[data.leiden.astype(int)]
        assert len(data) == len(np.unique(names)) == 96699
        assert data.include_in_major_stats.eq(data.ref >= 0).all() and (data.ref >= 0).sum() == 96595
        # CSC 计数按列连续存放。仅加载四个标记的非零行号及计数。
        genes = ad.io.read_elem(h["var"]).index
        x = h["layers/counts"]
        assert x.attrs["encoding-type"] == "csc_matrix" and genes.is_unique and len(genes) == 29634
        for gene in ("NKG7", "GNLY", "CD3D", "CD3E"):
            col = genes.get_loc(gene)
            a, b = x["indptr"][col:col+2]
            detected = np.zeros(len(data), dtype=bool)
            detected[x["indices"][a:b][x["data"][a:b] > 0]] = True
            data[gene] = detected
    return data, names, ref


def design(data):
    # 用任务 14 同一份本地 GEO SOFT 恢复真实配对，样本名末尾的数字不能作患者号。
    records = []
    with (ROOT / "data/interim/07_geo_family.txt").open(encoding="utf-8-sig") as lines:
        for line in lines:
            key, _, value = line.strip().partition(" = ")
            if key == "^SAMPLE":
                records.append({})
            elif key == "!Sample_title":
                records[-1]["sample"] = value
            elif key == "!Sample_characteristics_ch1":
                field, _, value = value.partition(": ")
                if field in ("patient id", "tissue origin abbrevation"):
                    records[-1][field] = value.strip()
    geo = pd.DataFrame(records).rename(columns={"patient id": "patient",
                                              "tissue origin abbrevation": "origin"})
    assert geo["sample"].is_unique
    meta = geo.set_index("sample").loc[sorted(data.Sample.unique())].copy()
    assert meta.origin.value_counts().to_dict() == {"nLung": 11, "tLung": 11, "tL/B": 4}
    assert data.Sample_Origin.astype(str).eq(data.Sample.astype(str).map(meta.origin)).all()
    assert meta.patient.nunique() == 16 and meta.patient.notna().all()
    meta["row"] = np.arange(len(meta))
    data["sample_id"] = data.Sample.astype(str).map(meta.row)
    pairs = meta.pivot(index="patient", columns="origin", values="row")[["tLung", "nLung"]].dropna()
    t, n = pairs.to_numpy(dtype=int).T
    assert len(t) == 10 and ((data.ref >= 0) & data.sample_id.isin(np.r_[t, n])).sum() == 77858
    print("组成分析 26 份 / 96,595 个，手术配对 10 对 / 77,858 个")
    return t, n, meta.origin.to_numpy()


def effects(counts, groups):
    # 沿用任务 7 的样本内乘法替零。全队列完全未映射的类别已剔除，不能当作样本零值。
    t, n, origin = groups
    raw = counts / counts.sum(axis=1, keepdims=True)
    zero = raw == 0
    delta = np.min(np.where(zero, np.inf, raw), axis=1, keepdims=True) / 2
    filled = np.where(zero, delta, raw * (1 - zero.sum(axis=1, keepdims=True) * delta))
    assert (filled > 0).all()
    np.testing.assert_allclose(filled.sum(axis=1), 1, rtol=0, atol=1e-12)
    log = np.log(filled)
    clr = log - log.mean(axis=1, keepdims=True)
    diff = clr[t] - clr[n]
    p = np.array([exact_p(d) for d in diff.T])
    normal = np.median(clr[origin == "nLung"], axis=0)
    return pd.DataFrame({
        "paired_median_pp": np.median(raw[t] - raw[n], axis=0) * 100,
        "clr_effect": np.median(diff, axis=0),
        "A_clr_effect": np.median(clr[origin != "nLung"], axis=0) - normal,
        "B_clr_effect": np.median(clr[origin == "tLung"], axis=0) - normal,
        "p_exact": p, "q_bh": false_discovery_control(p, method="bh"),
    })


def mixed_cluster(data, labels, mapping):
    # 单簇 Jaccard 最大者自动匹配，避免把参数改变后已经分开的 NK 和 T 再合并检验。
    original = data.leiden.astype(int).eq(3).to_numpy()
    assert original.sum() == 10043
    overlap = np.bincount(labels[original], minlength=len(mapping))
    j = overlap / (mapping.n_cells.to_numpy() + original.sum() - overlap)
    k = int(np.argmax(j))
    mapping["overlap_c3"] = overlap
    mapping["jaccard_c3"] = j
    mapping["best_c3_match"] = np.arange(len(j)) == k
    x = data.loc[labels == k]
    cd3 = x.CD3D | x.CD3E
    cyt = x.NKG7 & x.GNLY
    nk, t = x.Cell_type.eq("NK cells"), x.Cell_type.eq("T lymphocytes")
    # 两种作者粗标和两种细胞毒标记组合各占整簇至少 10%。另列 5% 与 15% 供核对。
    low = min(nk.mean(), t.mean(), (cyt & cd3).mean(), (cyt & ~cd3).mean())
    return dict(c3_match=int(mapping.at[k, "cluster"]), match_n=len(x),
                overlap_c3=overlap[k], jaccard_c3=j[k], recall_c3_pct=100 * overlap[k] / original.sum(),
                author_nk_pct=100 * nk.mean(), author_t_pct=100 * t.mean(),
                cd3d_or_e_pct=100 * cd3.mean(), nkg7_gnly_cd3_pct=100 * (cyt & cd3).mean(),
                nkg7_gnly_no_cd3_pct=100 * (cyt & ~cd3).mean(),
                **{f"mixed_{q:02d}": j[k] >= .5 and low >= q/100 for q in (5, 10, 15)})


def analyze(setting, labels, data, ref, groups):
    # 在全部有效细胞中按最大重叠给新簇整体映射大类，多簇可映到同一类。并列沿汇总表顺序。
    levels, z = np.unique(labels, return_inverse=True)
    m = len(levels)
    original = data.ref.to_numpy()
    valid = original >= 0
    overlap = np.zeros((m, len(ref)), dtype=int)
    np.add.at(overlap, (z[valid], original[valid]), 1)
    rows = np.arange(m)
    n = overlap.sum(axis=1)
    winner, runner = np.argsort(-overlap, axis=1, kind="stable")[:, :2].T
    top, second = overlap[rows, winner], overlap[rows, runner]
    mapping = pd.DataFrame(dict(setting=setting, cluster=levels, n_cells=np.bincount(z), n_valid=n,
                                mapped_type=ref.cell_type.to_numpy()[winner], n_top=top,
                                purity_pct=100 * top / np.where(n > 0, n, np.nan),
                                runner_up=ref.cell_type.to_numpy()[runner], n_second=second,
                                tied=(top == second) & (n > 0)))
    mapping.loc[n == 0, "mapped_type"] = None
    mapping.loc[second == 0, "runner_up"] = None
    mixed = mixed_cluster(data, z, mapping)
    assigned = winner[z[valid]]
    changed = (assigned != original[valid]).sum()
    assert changed == (n - top).sum()
    samples = data.sample_id.to_numpy()[valid]
    new = np.zeros((26, len(ref)), dtype=int)
    old = np.zeros_like(new)
    np.add.at(new, (samples, assigned), 1)
    np.add.at(old, (samples, original[valid]), 1)
    np.testing.assert_array_equal(new.sum(axis=1), old.sum(axis=1))
    kept = new.sum(axis=0) > 0
    test = effects(new[:, kept], groups)
    # 既列原 16 类效应，又在该档仍可辨的组分内重算定版，揭示 CLR 参照变化。
    common = effects(old[:, kept], groups) if not kept.all() else ref
    test["baseline_common_clr"] = common.clr_effect.to_numpy()
    test.index = np.flatnonzero(kept)
    test = test.reindex(ref.index)
    test.insert(0, "cell_type", ref.cell_type)
    test.insert(0, "setting", setting)
    test["mapped_cells"] = new.sum(axis=0)
    test["family_size"] = int(kept.sum())
    test["target"] = ref.robust_primary
    test["baseline_16_clr"] = ref.clr_effect
    sign = np.sign(test.clr_effect)
    same = sign * np.sign(ref.clr_effect) > 0
    same_ab = same & (sign * test.A_clr_effect > 0) & (sign * test.B_clr_effect > 0)
    results = {"direction_match": same, "q_lt_05": test.q_bh.lt(.05),
               "direction_match_common": sign * test.baseline_common_clr > 0,
               "three_directions_match": same_ab, "match_and_q_lt_05": same_ab & test.q_bh.lt(.05)}
    for field, values in results.items():
        test[field] = values.astype("boolean").where(kept)
    if setting == "baseline":
        for col in ("paired_median_pp", "clr_effect", "A_clr_effect", "B_clr_effect", "q_bh"):
            np.testing.assert_allclose(test[col], ref[col], rtol=0, atol=1e-12)
        assert changed == 0 and mixed["jaccard_c3"] == 1 and mixed["mixed_10"]
        for name, count in (("author_nk_pct", 7762), ("author_t_pct", 2280), ("cd3d_or_e_pct", 4327),
                            ("nkg7_gnly_cd3_pct", 3644), ("nkg7_gnly_no_cd3_pct", 5114)):
            np.testing.assert_allclose(mixed[name] * 10043 / 100, count)
        print("已复核定版 16 类配对原始差、三设计 CLR、BH q，误差 ≤ 1e-12。簇 3 五项计数相符。")
    pc, res, hvg = SETTINGS[setting]
    summary = dict(setting=setting, pcs=pc, resolution=res, hvg=hvg, n_clusters=m,
                   family_size=kept.sum(), missing_types=" / ".join(ref.cell_type[~kept]),
                   n_changed=changed, changed_pct=100 * changed / valid.sum(),
                   n_evaluable=(kept & ref.robust_primary).sum(),
                   **{"n_" + key: test.loc[test.target, key].sum() for key in results}, **mixed)
    print(setting, "原七项 可评 / 同向 / 显著 / 同向且重过判据", summary["n_evaluable"],
          summary["n_direction_match"], summary["n_q_lt_05"], summary["n_match_and_q_lt_05"],
          "大类数", kept.sum(), "换类数", changed, "Jaccard", round(mixed["jaccard_c3"], 4),
          "混合", mixed["mixed_10"], "不可分", summary["missing_types"], flush=True)
    return mapping, test, summary


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check-inputs", action="store_true", help="只重算定版做数值自检，不导出")
    args = parser.parse_args()
    data, names, ref = source()
    groups = design(data)
    if args.check_inputs:
        analyze("baseline", data.leiden.astype(int).to_numpy(), data, ref, groups)
        return
    maps, tests, summaries = [], [], []
    for setting in SETTINGS:
        with np.load(RUNS / f"{setting}.npz", allow_pickle=False) as run:
            np.testing.assert_array_equal(run["obs_names"], names)
            labels = run["labels"]
            config = json.loads(run["summary"].item())
        assert config["setting"] == setting and config["theta"] == 2
        assert tuple(config[k] for k in ("pcs", "resolution", "hvg")) == SETTINGS[setting]
        assert config["n_clusters"] == len(np.unique(labels))
        assert labels.shape == (len(names),) and np.issubdtype(labels.dtype, np.integer)
        if setting == "baseline":
            np.testing.assert_array_equal(labels, data.leiden.astype(int).to_numpy())
        mapping, test, summary = analyze(setting, labels, data, ref, groups)
        assert test.loc[test.mapped_cells.eq(0), ["clr_effect", "q_bh", "direction_match", "q_lt_05"]].isna().all().all()
        assert mapping.n_valid.sum() == test.mapped_cells.sum() == 96595
        maps.append(mapping)
        tests.append(test)
        summaries.append(summary)
    for key, frame in (("mapping", pd.concat(maps)), ("effects", pd.concat(tests)),
                       ("summary", pd.DataFrame(summaries))):
        path = TABLES / f"16c_{key}.csv"
        tmp = path.with_suffix(".tmp.csv")
        frame.to_csv(tmp, index=False, float_format="%.12g", encoding="utf-8-sig")
        assert pd.read_csv(tmp).shape == frame.shape
        tmp.replace(path)
        print(path.name, frame.shape)


if __name__ == "__main__":
    main()
