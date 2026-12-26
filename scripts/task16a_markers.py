"""任务 16A。亚簇标记、功能组合和任务 10 发送端配体的巨噬内部构成。"""
from task16a_macrophage import GENES, KEYS, TAB, WORK, inputs, save
import argparse
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata


MODULES = {
    "hla": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1"],
    "angio": ["VEGFA", "SPP1"],
    "reg": ["IL10", "CD163", "MRC1"],
    "lipid": ["TREM2", "APOE"],
}
LABELS = dict(hla="抗原呈递相关", angio="血管生成相关", reg="免疫抑制相关", lipid="脂质代谢相关")
LIGANDS = ["IL10", "VEGFA", "VEGFB", "CXCL9"]


def differential(genes, partitions):
    """一次计算每基因的平均秩，复用于六个分区。仅以校正并列秩的 Wilcoxon Z 排名。"""
    x = sparse.load_npz(WORK / "expression.npz").tocsc()
    n, p = x.shape
    assert (n, p) == (18993, len(genes)) and x.data.min() > 0
    keys, codes = [], []
    for (space, r), y in partitions.items():
        np.testing.assert_array_equal(np.unique(y), np.arange(y.max()+1))
        codes.append(y + len(keys))
        keys.extend((space, r, c) for c in range(y.max()+1))
    groups = np.stack(codes, axis=1)
    size = np.bincount(groups.ravel())
    std = np.sqrt(size * (n - size) / (n * (n-1)))
    z = np.zeros((len(keys), p))
    for j in np.flatnonzero(np.diff(x.indptr)):
        i = slice(x.indptr[j], x.indptr[j+1])
        cells, val = x.indices[i], x.data[i]
        # m 个正值，零值的中心秩为 -m/2，正值的秩从 n-m+1 开始。
        m = len(val)
        # 表达存为单精度，排序前升为双精度，避免秩平方和受单精度舍入影响。
        centered = rankdata(val.astype(np.float64)) + n - m - (n+1)/2
        norm = np.sqrt((n-m) * (m/2)**2 + np.sum(centered**2))
        if not norm:
            continue
        sums = np.bincount(groups[cells].ravel(), weights=np.repeat(centered + m/2, len(codes)),
                           minlength=len(keys)) - size * m/2
        z[:, j] = sums / (std * norm)
    # 用含零值的完整秩向量独立核对全部重点基因。
    err = 0.
    for gene in GENES:
        j = genes.get_loc(gene)
        ranks = rankdata(x[:, j].toarray().ravel().astype(np.float64)) - (n+1)/2
        if ranks.any():
            check = np.bincount(groups.ravel(), weights=np.repeat(ranks, len(codes)))
            expected = check / (std * np.linalg.norm(ranks))
            err = max(err, np.max(np.abs(z[:, j]-expected)))
            np.testing.assert_allclose(z[:, j], expected, atol=1e-9, rtol=0)
    rows = []
    for k, (space, r, c) in enumerate(keys):
        pick = np.argsort(-z[k], kind="stable")[:20]
        sub = x[:, pick].toarray().astype(float)
        mask = partitions[space, r] == c
        rows.append(pd.DataFrame(dict(
            space=space, resolution=r, cluster=c, rank=np.arange(1, 21), gene=genes[pick],
            wilcoxon_z=z[k, pick], mean_in=sub[mask].mean(0), mean_out=sub[~mask].mean(0),
            detected_in_pct=100*(sub[mask] > 0).mean(0), detected_out_pct=100*(sub[~mask] > 0).mean(0))))
    print("Wilcoxon Z 面板核对通过，最大误差", err, "分区数", len(codes), "亚簇总数", len(keys))
    save(pd.concat(rows, ignore_index=True), "markers_top20")


def profiles(obs, panel, raw, selected, partitions):
    """每个基因按所有巨噬细胞标准化。可同时满足多种标记组合，也可全部不满足。"""
    means, sds = panel.mean(), panel.std(ddof=0)
    assert (sds > 0).all()
    profiles, states = [], []
    for (space, r), y in partitions.items():
        for c in sorted(np.unique(y)):
            mask = y == c
            avg = panel[mask].mean()
            z = (avg - means) / sds
            pos = raw[mask] > 0
            info = dict(space=space, resolution=r, cluster=c, cells=mask.sum())
            profiles.append(pd.DataFrame(dict(
                **info, gene=GENES, hvg=selected, mean_log1p=avg, mean_z=z,
                detected_n=pos.sum(), detected_pct=100*pos.mean(), all_macro_mean=means,
                samples_detected=pos.groupby(obs.Sample[mask]).any().sum())))
            tags = []
            for key, genes in MODULES.items():
                # HLA 至少 3/4 高于总体均值，IL10 需伴 CD163 或 MRC1，
                # VEGFA/SPP1 及 TREM2/APOE 各要求两基因均高。另报同细胞检出。
                high = z[genes] > 0
                joint = pos[genes]
                if key == "hla":
                    passed = high.sum() >= 3
                    detected = joint.sum(axis=1) >= 3
                elif key == "reg":
                    passed = high.IL10 and high.sum() >= 2
                    detected = joint.IL10 & (joint.CD163 | joint.MRC1)
                else:
                    passed = high.all()
                    detected = joint.all(axis=1)
                info[key+"_mean_z"] = z[genes].mean()
                info[key+"_joint_pct"] = 100 * detected.mean()
                info[key+"_above"] = "|".join(high.index[high])
                if passed and z[genes].mean() > 0:
                    tags.append(key)
            tags.sort(key=lambda key: -info[key+"_mean_z"])
            info["candidate_programs"] = "＋".join(LABELS[k] for k in tags) if tags else "四组标记未达组合条件"
            states.append(info)
    save(pd.concat(profiles, ignore_index=True), "markers_panel")
    df = pd.DataFrame(states)
    top = pd.read_csv(TAB / "16a_markers_top20.csv").query("rank <= 3")
    ids = ["space", "resolution", "cluster"]
    df = df.merge(top.groupby(ids).gene.agg("/".join).rename("top3"), on=ids, validate="one_to_one")
    df["working_label"] = df.top3 + " · " + df.candidate_programs
    save(df, "states")
    print(df.query("resolution == 0.8")[ids + ["cells", "working_label"]].to_string(index=False))


def ligands(obs, panel, pairs, partitions):
    """贡献按任务 10 的 log1p(CP10k) 分解。另报每个样本等权的贡献及单细胞强度。"""
    focus = pd.read_csv(TAB / "10_focus.csv")
    ref = focus[(focus.source == "Macrophage") & focus.ligand.isin(LIGANDS)]
    ref = ref.drop_duplicates("ligand").set_index("ligand")
    pools = dict(all=np.ones(len(obs), bool), tumor=obs.Sample_Origin.ne("nLung").to_numpy(),
                 normal=obs.Sample_Origin.eq("nLung").to_numpy(),
                 paired_tumor=obs.Sample.isin(pairs.tumor).to_numpy(),
                 paired_normal=obs.Sample.isin(pairs.normal).to_numpy())
    results = []
    for pool, mask in pools.items():
        values = panel.loc[mask, LIGANDS]
        samples = obs.Sample[mask]
        total = values.sum()
        by_sample = values.groupby(samples).sum()
        if pool in ("all", "normal", "tumor"):
            np.testing.assert_allclose((values > 0).mean(), ref.loc[LIGANDS, pool+"_ligand_prop"], atol=1e-9)
            print(pool, len(values), "检出率复核任务 10", (values > 0).mean().round(5).to_dict())
        for (space, r), y in partitions.items():
            for c in np.unique(y):
                selected = y[mask] == c
                sub = values[selected]
                # 不存在该簇时贡献为零。样本总表达为零时不定义其内部来源份额。
                contribution = sub.groupby(samples[selected]).sum().reindex(by_sample.index, fill_value=0)
                share = contribution.div(by_sample.where(by_sample > 0))
                n = samples[selected].value_counts()
                means = sub.groupby(samples[selected]).mean().loc[n[n >= 5].index]
                results.append(pd.DataFrame(dict(
                    pool=pool, space=space, resolution=r, cluster=c, ligand=LIGANDS,
                    cells=len(sub), detected_n=(sub > 0).sum(), detected_pct=(sub > 0).mean()*100,
                    mean_log1p=sub.mean(), samples_ge5=len(means), mean_of_sample_means_ge5=means.mean(),
                    pooled_share_pct=100*sub.sum()/total, expressing_samples=share.count(),
                    mean_sample_share_pct=100*share.mean())))
    df = pd.concat(results, ignore_index=True)
    group = ["pool", "space", "resolution", "ligand"]
    for key in ("pooled_share_pct", "mean_sample_share_pct"):
        np.testing.assert_allclose(df.groupby(group)[key].sum(), 100)
        df[key+"_rank"] = df.groupby(group)[key].rank(method="min", ascending=False).astype(int)
    save(df, "ligand_sources")
    tops = df.query("resolution == 0.8 and pool == 'tumor' and pooled_share_pct_rank == 1")
    print(tops.round(4).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume", action="store_true", help="输入与分区不变时跳过已导出表格")
    args = parser.parse_args()
    ix, genes, obs, _, pairs = inputs()
    partitions = {key: np.load(WORK / f"{name}.npy") for key, name in KEYS.items()}
    with np.load(WORK / "features.npz") as d:
        np.testing.assert_array_equal(ix, d["ix"])
        np.testing.assert_array_equal(GENES, d["genes"])
        panel = pd.DataFrame(d["panel"].astype(float), columns=GENES, index=obs.index)
        raw = pd.DataFrame(d["raw"], columns=GENES, index=obs.index)
        selected = d["selected"]
    if not (args.resume and (TAB / "16a_ligand_sources.csv").is_file()):
        ligands(obs, panel, pairs, partitions)
    if not (args.resume and (TAB / "16a_markers_top20.csv").is_file()):
        differential(genes, partitions)
    profiles(obs, panel, raw, selected, partitions)
