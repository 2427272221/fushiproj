"""任务 16A。用中间分辨率展示连续状态，以全分区交叉表追踪边界。"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "results/tables"
WORK = ROOT / "tmp/task16a"
IDS = ["space", "resolution", "cluster"]
# 展示名称标明决定命名的标记。显著性和配体贡献不参与命名，保留所有程序的原始分数。
LABELS = {
    0: "FABP4/MARCO · HLA-II 高表达，抗原呈递相关",
    1: "TMSB4X/FTH1 · FABP4 阳性，功能未定",
    2: "IER3/NFKBIA · VEGFA/SPP1 血管生成相关",
    3: "F13A1/FOLR2 · IL10/CD163 免疫抑制相关，兼有血管生成标记",
    4: "INHBA/PDLIM1 · FABP4 阳性，功能未定",
    5: "APOE/PLA2G7 · TREM2/APOE 脂质代谢相关",
    6: "S100A8/VCAN · 单核样标记，伴脂质代谢及 HLA-II 信号",
    7: "RPLP1/RPL13 · 核糖体标记突出，功能未定",
    8: "CD9/LGALS3 · HLA-II 偏高，抗原呈递相关",
}


def export(df, key):
    file = TAB / f"16a_{key}.csv"
    tmp = file.with_suffix(".tmp.csv")
    df.to_csv(tmp, index=False, float_format="%.11g", encoding="utf-8-sig")
    assert pd.read_csv(tmp).shape == df.shape
    tmp.replace(file)
    print(file.name, df.shape)


def main():
    states, sizes, effects, src = [pd.read_csv(TAB / f"16a_{key}.csv") for key in
                                    ("states", "cluster_sizes", "paired_clr", "ligand_sources")]
    assert len(states) == len(sizes) == len(effects) == 82
    for (space, r), q in effects.groupby(IDS[:2]):
        print(space, r, "分区内 q<0.05", (q.q_bh < .05).sum(), "/", len(q))
    joint = states.merge(sizes, on=IDS+["cells"], validate="1:1").merge(effects, on=IDS, validate="1:1")
    mid = joint.query("space=='harmony' and resolution==.8").sort_values("cluster").copy()
    assert mid.cluster.tolist() == list(LABELS) and mid.cells.sum() == 18993
    assert mid.loc[mid.hla_mean_z.idxmax(), "cluster"] == 0
    for key, k in [("angio", 2), ("reg", 3), ("lipid", 5)]:
        assert mid.loc[mid[key+"_mean_z"].idxmax(), "cluster"] == k
    mid.insert(3, "display_name", mid.cluster.map(LABELS))
    lig = src.query("space=='harmony' and resolution==.8")
    for group in ("tumor", "paired_tumor"):
        values = lig.loc[lig.pool.eq(group)]
        shares = values.pivot(index="cluster", columns="ligand", values="pooled_share_pct")
        np.testing.assert_allclose(shares.sum(), 100)
        mid = mid.join(shares.add_prefix(group+"_").add_suffix("_share_pct"), on="cluster")
        print(group, "H2+H3 占比", shares.loc[[2, 3]].sum().round(3).to_dict())
        print("单细胞均值最高", values.loc[values.groupby("ligand").mean_log1p.idxmax(),
                                    ["ligand", "cluster", "cells", "mean_log1p"]].to_string(index=False))
    export(mid.drop(columns="working_label"), "subgroups")
    # 报告每对簇的交、并和两种分母；允许一对多，跨分辨率不能直接按簇号对应。
    ref = np.load(WORK / "harmony_8.npy")
    np.testing.assert_array_equal(np.bincount(ref), mid.cells)
    rows = []
    for (space, r), group in sizes.groupby(IDS[:2]):
        if space == "harmony" and r == .8:
            continue
        y = np.load(WORK / f"{space}_{round(10*r)}.npy")
        cross = np.zeros((len(mid), len(group)), dtype=int)
        np.add.at(cross, (ref, y), 1)
        a, b = cross.sum(1), cross.sum(0)
        np.testing.assert_array_equal(a, mid.cells)
        np.testing.assert_array_equal(b, group.sort_values("cluster").cells)
        for i, j in zip(*np.nonzero(cross), strict=True):
            overlap = cross[i,j]
            rows.append(dict(space=space, resolution=r, display_cluster=i, cluster=j,
                             intersection=overlap, display_pct=100*overlap/a[i],
                             other_pct=100*overlap/b[j], jaccard=overlap/(a[i]+b[j]-overlap)))
    frame = pd.DataFrame(rows)
    print(frame.query("space=='harmony' and display_cluster in [2,3] and display_pct > 5").round(3).to_string(index=False))
    export(frame, "alignment")


if __name__ == "__main__":
    main()
