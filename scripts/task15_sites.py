"""任务 15 的预选流程。只处理本地 MC3 汇总和参考文件，不加载模型。"""
import gzip
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
LOCAL = ROOT / "data/interim/15_local"
TABLE = ROOT / "results/tables"
NOTE = ROOT / "notes/15_esm.md"
SITES = TABLE / "15_esm_sites.csv"
PRIMARY = ("TP53", "STK11", "KEAP1")
OTHER = ("KRAS", "EGFR", "BRAF", "PIK3CA")
LONG = ("TTN", "MUC16")
GENES = PRIMARY + OTHER + LONG
# 采用与 MC3 野生型残基相符的 GRCh37 蛋白版本。KRAS 选 188 aa 的 4B。
PROTEINS = dict(zip(GENES, (
    "ENSP00000269305.4", "ENSP00000324856.6", "ENSP00000377245.1",
    "ENSP00000308495.3", "ENSP00000275493.2", "ENSP00000288602.6",
    "ENSP00000263967.3", "ENSP00000467141.1", "ENSP00000381008.2",
), strict=True))
INPUT_SHA = {
    "mc3.gz": "74b9e74212d6d2e80c171e08985b182fccfca25d1741d3900b941c5ea2734ce8",
    "hotspots.xls": "7856cb650b7f2d4f82448c2e08c275eb5f828adcfcdd13f33cc6f749288014d9",
    "GRCh37.fa.gz": "fb273bd847bec62184c873431bd76bae8f41f51c14267f9552d3fa2786dbf104",
    "config.json": "e512f68ec444d99477703a9806639ca83da3dbc19f6c5fe428d6e5b7460972dc",
    "vocab.txt": "0b82cc0a7c7cf9e567b1e5892d793285b9fbae822c964ca48696f7db44598e03",
    "esm150.safetensors": "c3f1da8aea53bddd32c246c86168c23b9fd72341fb9db9a94436f855f5053566",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def sequences():
    lookup = {v: k for k, v in PROTEINS.items()}
    result = {}
    with gzip.open(LOCAL / "GRCh37.fa.gz", "rt") as f:
        for block in f.read().split(">")[1:]:
            header, *lines = block.splitlines()
            gene = lookup.get(header.split()[0])
            if gene:
                result[gene] = "".join(lines)
    assert set(result) == set(GENES)
    return result


def choose():
    # 只有从原始目录重建清单时才需要读取 xls，复算发布表无需安装 xlrd。
    import xlrd

    for name in ("mc3.gz", "hotspots.xls", "GRCh37.fa.gz"):
        assert sha(LOCAL / name) == INPUT_SHA[name], name
    df = pd.read_csv(LOCAL / "mc3.gz", sep="\t",
                     usecols=["sample", "effect", "gene", "Amino_Acid_Change"])
    assert df["sample"].str.endswith("-01").all()
    miss = df[df.effect.eq("Missense_Mutation")]
    print("总记录、样本、错义", len(df), df["sample"].nunique(), len(miss))
    assert (len(df), df["sample"].nunique(), len(miss)) == (196952, 513, 117318)
    d = miss[miss.gene.isin(GENES)].copy()
    d["donor"] = d["sample"].str[:12]
    d[["wt", "pos", "mut"]] = d.Amino_Acid_Change.str.extract(r"^p\.([A-Z])(\d+)([A-Z])$")
    d["pos"] = d.pos.astype(int)
    seq = sequences()
    assert (d.pos > 0).all() and d.wt.ne(d.mut).all()
    assert all(seq[r.gene][r.pos-1] == r.wt for r in d.itertuples())
    print("野生型一致记录数", len(d), "长度", {g: len(seq[g]) for g in GENES})
    # 坐标层面排除目录中任意热点。选入热点时还要比对具体替换。
    sheet = xlrd.open_workbook(LOCAL / "hotspots.xls").sheet_by_name("SNV-hotspots")
    head = sheet.row_values(0)
    catalog = set()
    for i in range(1, sheet.nrows):
        row = dict(zip(head, sheet.row_values(i)))
        pos = str(row["Amino_Acid_Position"])
        if row["judgement"] == "RETAIN" and pos.isdigit():
            catalog.add((row["Hugo_Symbol"], int(pos), row["ref"],
                         row["Variant_Amino_Acid"].split(":")[0]))
    coords = {(g, p) for g, p, *_ in catalog}
    n_site = d.groupby(["gene", "pos"]).donor.nunique()
    n_var = d.groupby(["gene", "pos", "wt", "mut"]).donor.nunique()
    rng = np.random.default_rng(15)
    controls = set()
    for gene in LONG:
        pool = sorted(p for p, n in n_site[gene].items() if n == 1 and (gene, p) not in coords)
        print(gene, "可抽取位点", len(pool))
        controls.update((gene, int(p)) for p in rng.choice(pool, 30, replace=False))
    rows = []
    for (g, p, w, m), n in n_var.items():
        key = g, p
        donors = int(n_site[key])
        matched = (g, p, w, m) in catalog
        if g in PRIMARY + OTHER and donors >= 2 and matched:
            group = "hotspot" if g in PRIMARY else "activation"
        elif g in PRIMARY and donors == 1 and key not in coords:
            group = "nonhotspot"
        elif key in controls:
            group = "passenger"
        else:
            continue
        rows.append([group, g, p, w, m, int(n), donors, matched])
    # 用户指定但本队列未检出的参考替换，与实测 R248 替换严格隔离。
    ref = ("TP53", 248, "R", "Q")
    assert ref in catalog and ref not in n_var.index
    rows.append(["reference", *ref, 0, int(n_site[ref[:2]]), True])
    x = pd.DataFrame(rows, columns=["group", "gene", "pos", "wt", "mut",
                                     "n_variant_donors", "n_site_donors", "catalog_match"])
    x["variant"] = x.wt + x.pos.astype(str) + x.mut
    x["protein"] = x.gene.map(PROTEINS)
    assert not x.duplicated(["gene", "variant"]).any()
    counts = x.groupby(["group", "gene"]).pos.nunique()
    print("各组残基数", counts.to_string(), "总替换行数", len(x), sep="\n")
    assert counts["hotspot"].sum() == 51 and counts["nonhotspot"].sum() >= 30
    assert counts["passenger"].sum() == 60 and counts["activation"].sum() == 21
    assert set(counts["nonhotspot"].index) == set(PRIMARY)
    return x


def manifest(x):
    lines = ["## 计算前固定的位点清单", "",
             "括号内为该替换在队列中的去重人数。位点数按基因和残基位置去重，分组以本表为准。", "",
             "| 组别 | 基因 | 残基数 | 替换及人数 |", "|---|---|---:|---|"]
    for group, name in [("hotspot", "驱动热点"), ("nonhotspot", "同基因非热点"),
                        ("passenger", "乘客对照"), ("activation", "激活相关基因，另列"),
                        ("reference", "仅参考")]:
        for gene, s in x[x.group == group].groupby("gene"):
            variants = "、".join(f"{r.variant}({r.n_variant_donors})" for r in s.itertuples())
            lines.append(f"| {name} | {gene} | {s.pos.nunique()} | {variants} |")
    return "\n".join(lines)


if __name__ == "__main__":
    x = choose()
    TABLE.mkdir(parents=True, exist_ok=True)
    frozen = x.to_csv(index=False, lineterminator="\n")
    if SITES.exists():
        assert SITES.read_text(encoding="utf-8") == frozen
    else:
        SITES.write_text(frozen, encoding="utf-8")
    content = NOTE.read_text(encoding="utf-8")
    if "<!-- SITES -->" in content:
        NOTE.write_text(content.replace("<!-- SITES -->", manifest(x)), encoding="utf-8")
    else:
        assert manifest(x) in content
    # 与推理脚本一致，按 LF 换行核对，兼容 Windows 检出后的 CRLF。
    print("核对预选清单 SHA256", hashlib.sha256(frozen.encode("utf-8")).hexdigest())
