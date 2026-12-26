"""任务 17。先核查本地原表与样本交集，输出汇总和仅在本地保留的未打分数据。"""
from pathlib import Path
import gzip
import hashlib
import json

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "results/tables"
LOCAL = ROOT / "data/interim/17_local"
MC3 = ROOT / "data/interim/15_local/mc3.gz"
SIG = {"Treg": ["FOXP3", "IL2RA", "CTLA4"],
       "Cytotoxic": ["NKG7", "GNLY", "KLRD1", "NCAM1"],
       "B_lineage": ["CD79A", "MS4A1", "CD19"]}
GENES = ["TP53", "STK11", "KEAP1", "KRAS", "EGFR"]
OUTCOMES = list(SIG) + ["TMB"]
NONSILENT = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
             "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Splice_Site",
             "Translation_Start_Site", "Nonstop_Mutation"}
MB = 38.0
INPUTS = {
    LOCAL / "HiSeqV2.gz": "5432e5a67fc4c4fd6ca22f76f18494756f0e8409a8969df3157935f39947aa00",
    MC3: "74b9e74212d6d2e80c171e08985b182fccfca25d1741d3900b941c5ea2734ce8",
    LOCAL / "LUAD_clinicalMatrix": "0e7a7fa7773a44326d2270160201b059c50c8a0c75359359a8639772497db59a",
    LOCAL / "LUAD_survival.txt": "224589c8088c56804e871d91062259afabfab6ceebab952c3837e6209d78e115",
}
CACHE = LOCAL / "inputs.tsv.gz"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save(df, name):
    """只允许无条码的汇总表进入 results。"""
    assert df.columns.is_unique and not df.empty
    assert not {"sample", "sampleID", "_PATIENT", "patient", "barcode"}.intersection(df.columns)
    content = df.to_csv(index=False, float_format="%.15g", lineterminator="\n")
    assert "TCGA-" not in content and "GSM0" not in content
    dest = TAB / f"17_{name}.csv"
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(content, encoding="utf-8")
    tmp.replace(dest)
    print(dest.name, df.shape, flush=True)


def expression():
    # 流式检查每行宽度和基因名，内存中仅保留指定标记。
    genes = set(sum(SIG.values(), []))
    rows, seen = {}, set()
    with gzip.open(LOCAL / "HiSeqV2.gz", "rt") as f:
        ids = pd.Index(f.readline().rstrip("\r\n").split("\t")[1:])
        assert ids.is_unique and ids.str.fullmatch(r"TCGA-[0-9A-Z]{2}-[0-9A-Z]{4}-(01|02|11)").all()
        for line in f:
            key, nums = line.rstrip("\r\n").split("\t", 1)
            assert nums.count("\t") == len(ids)-1 and key not in seen
            seen.add(key)
            if key in genes:
                rows[key] = np.asarray(nums.split("\t"), dtype=float)
    assert len(seen) == 20530
    df = pd.DataFrame(rows, index=ids)
    assert np.isfinite(df.values).all() and df.min().min() >= 0
    print("表达矩阵", (len(seen), len(df)), "标记", len(rows), "/", len(genes))
    return df


def clinical(name, key, fields):
    df = pd.read_csv(LOCAL / name, sep="\t", usecols=[key, "_PATIENT", *fields],
                     dtype={"sample_type_id": str} if key == "sampleID" else None)
    df = df.set_index(key)
    assert df.index.is_unique
    df = df[df.index.str.endswith("-01")]
    assert (df.index.str[:12] == df["_PATIENT"]).all() and df["_PATIENT"].is_unique
    return df


def mutations():
    coord = ["sample", "chr", "start", "end", "reference", "alt"]
    m = pd.read_csv(MC3, sep="\t", usecols=coord+["effect", "gene"], dtype={"chr": str})
    ids = pd.Index(m["sample"].unique())
    assert len(m) == 196952 and len(ids) == 513 and ids.str.endswith("-01").all()
    ns = m[m.effect.isin(NONSILENT)].copy()
    assert NONSILENT == set(ns.effect)
    # 同一变异可能有多条注释。按样本、坐标和等位基因去重，分别核对计数。
    one = ns.drop_duplicates(coord)
    n = one.groupby("sample").size().reindex(ids, fill_value=0)
    counts = pd.DataFrame({"nonsilent": n})
    for gene in GENES:
        hit = ns.loc[ns.gene == gene].drop_duplicates(coord)
        counts[gene] = hit.groupby("sample").size().reindex(ids, fill_value=0)
        assert counts[gene].le(n).all()
    print("MC3 记录、非沉默行、去重后、仅有沉默或其他记录的样本", len(m), len(ns), len(one), n.eq(0).sum())
    return counts, len(ns), len(one)


def main():
    for path, sha in INPUTS.items():
        assert digest(path) == sha, path.name
    expr = expression()
    mut, nrows, unique = mutations()
    clin = clinical("LUAD_clinicalMatrix", "sampleID", ["sample_type_id", "sample_type"])
    os = clinical("LUAD_survival.txt", "sample", ["OS", "OS.time", "Redaction"])
    tumor, normal, recurrence = (expr.index[expr.index.str.endswith(c)] for c in ("-01", "-11", "-02"))
    assert tumor.str[:12].is_unique and normal.str[:12].is_unique
    # 共同的 15 字符样本键包含组织类型。患者键只用于寻找配对正常组织。
    em = tumor.intersection(mut.index)
    main_ids = em.intersection(clin.index)
    assert main_ids.isin(os.index).all()
    cc, ss = clin.loc[main_ids], os.loc[main_ids]
    assert cc.sample_type_id.eq("01").all() and ss.Redaction.isna().all()
    assert ss.OS.isin([0, 1]).all() and ss["OS.time"].dropna().ge(0).all()
    ok = ss["OS.time"] > 0
    pairs = main_ids.str[:12].intersection(normal.str[:12])
    flow = dict(expression_genes=20530, expression_samples=len(expr), tumor=len(tumor),
                recurrence_excluded=len(recurrence), normal=len(normal), mc3=len(mut),
                nonsilent_rows=nrows, nonsilent_unique=unique, clinical01=len(clin),
                survival01=len(os), expression_mc3=len(em), tumor_no_mc3=len(tumor)-len(em),
                mc3_no_tumor_rna=len(mut)-len(em), main=len(main_ids),
                main_patient_count=main_ids.str[:12].nunique(), main_with_os=len(ss),
                clinical_ffpe_label=cc.sample_type.eq("FFPE Scrolls").sum(),
                pairs=len(pairs), normal_only=len(normal)-len(pairs), tumor_only=len(main_ids)-len(pairs),
                os_missing=ss["OS.time"].isna().sum(), os_zero=ss["OS.time"].eq(0).sum(),
                os_excluded_events=ss.loc[~ok, "OS"].sum(), os_valid=ok.sum(),
                os_events=ss.loc[ok, "OS"].sum(), os_censored=ss.loc[ok, "OS"].eq(0).sum())
    assert [len(tumor), len(normal), len(main_ids), len(pairs), ok.sum()] == [515, 59, 509, 58, 496]
    print("流向", {k: int(v) for k, v in flow.items()})
    save(pd.DataFrame([flow]), "cohort")
    dist = []
    for label, markers in SIG.items():
        usable = []
        for g in markers:
            present = g in expr
            used = present and expr.loc[main_ids, g].std(ddof=1) > 0
            if used:
                usable.append(g)
            for pop, ix in [("matrix", expr.index), ("tumor_all", tumor), ("main", main_ids), ("normal", normal)]:
                row = dict(signature=label, marker=g, population=pop, n=len(ix), present=present,
                           used=bool(used), reason="included" if used else ("constant" if present else "absent"))
                if present:
                    v = expr.loc[ix, g]
                    row.update(detected=int((v > 0).sum()), detect_pct=(v > 0).mean()*100,
                               minimum=v.min(), q25=v.quantile(.25), median=v.median(),
                               q75=v.quantile(.75), maximum=v.max(), mean=v.mean(), sd=v.std(ddof=1))
                dist.append(row)
        assert usable, label
    dist = pd.DataFrame(dist)
    save(dist, "marker_coverage")
    print(dist[dist.population.eq("main")][["marker", "used", "detected", "median", "q25", "q75"]].round(4).to_string(index=False))
    counts = mut.loc[main_ids, GENES].gt(0).sum()
    groups = pd.DataFrame({"gene": GENES, "mutant": counts.values, "wildtype": len(main_ids)-counts.values})
    save(groups, "groups")
    print(groups.to_string(index=False))
    # 只在忽略目录缓存必需列。未进主集的肿瘤没有突变分组或生存值。
    data = expr.loc[tumor.append(normal)].copy()
    data["population"] = np.where(data.index.isin(main_ids), "main",
                                  np.where(data.index.isin(normal), "normal", "rna_only"))
    data = data.join(mut.loc[main_ids]).join(ss[["OS", "OS.time"]])
    data.index.name = "sample"
    data.to_csv(CACHE, sep="\t", compression={"method": "gzip", "mtime": 0})
    tracked = [CACHE, *(TAB / f"17_{key}.csv" for key in ["cohort", "marker_coverage", "groups"])]
    (LOCAL / "preflight.json").write_text(json.dumps({p.name: digest(p) for p in tracked}, indent=2))
    print("预检完成，未计算签名或关联。")


if __name__ == "__main__":
    main()
