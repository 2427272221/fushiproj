"""从发布表独立核对任务 15，不调用推理和统计脚本。"""
import csv
import hashlib
import json
import math
import statistics as st
from collections import Counter, defaultdict
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "results/tables"


def read(name):
    with (TABLE / f"15_esm_{name}.csv").open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def close(x, y):
    assert math.isclose(float(x), float(y), rel_tol=1e-7, abs_tol=1e-14), (x, y)


def main():
    run = json.loads((TABLE / "15_esm_run.json").read_text())
    plan = (TABLE / "15_esm_sites.csv").read_text(encoding="utf-8")
    digest = hashlib.sha256(plan.encode()).hexdigest()
    assert digest == run["selection_sha256_lf"] == run["pilot"]["selection_sha256_lf"]
    raw = read("scores")
    selected = read("sites")
    assert len(selected) == len(raw) == 262
    sites = defaultdict(list)
    variants = defaultdict(list)
    keys = set()
    for src, row in zip(selected, raw, strict=True):
        assert all(row[k] == v for k, v in src.items())
        g, pos, v = row["gene"], row["pos"], row["variant"]
        assert v == row["wt"] + pos + row["mut"]
        assert (g, v) not in keys
        keys.add((g, v))
        llr = float(row["ln_p_mut"]) - float(row["ln_p_wt"])
        close(llr, row["llr"])
        if (g, v) == ("TP53", "R175H"):
            assert abs(run["pilot"]["llr"] - llr) < 1e-5
        if row["group"] == "reference":
            assert (g, v, row["site_llr"], row["n_variant_donors"]) == ("TP53", "R248Q", "", "0")
            continue
        assert int(row["n_variant_donors"]) > 0
        sites[g, pos].append((row["group"], llr, row["site_llr"]))
        variants[g, pos].append(v)
    assert len(sites) == run["n_positions"] == 194 and len(sites["TP53", "248"]) == 3
    assert sum(map(len, variants.values())) == run["n_variants_observed"] == 261
    assert set(variants["TP53", "248"]) == {"R248L", "R248P", "R248W"}
    residues = read("residues")
    saved_sites = {(r["gene"], r["pos"]): r for r in residues}
    assert len(saved_sites) == len(residues) and saved_sites.keys() == sites.keys()
    groups, genes, sub = defaultdict(list), defaultdict(list), defaultdict(list)
    for (g, pos), obs in sites.items():
        value = st.mean(x[1] for x in obs)
        tag = obs[0][0]
        check = saved_sites[g, pos]
        assert check["group"] == tag and int(check["variants"]) == len(obs)
        assert check["substitutions"].split("|") == variants[g, pos]
        close(value, check["site_llr"])
        for group, _, saved in obs:
            assert tag == group
            close(value, saved)
        groups[tag].append(value)
        genes[g].append(value)
        sub[g, tag].append(value)
    assert {k: len(v) for k, v in groups.items()} == dict(
        hotspot=51, nonhotspot=62, passenger=60, activation=21)
    for name, cols, values in [("genes", ["gene"], genes), ("groups", ["group"], groups),
                                ("gene_groups", ["gene", "group"], sub)]:
        lines = read(name)
        assert len(values) == len(lines)
        for row in lines:
            k = tuple(row[x] for x in cols)
            v = values[k if len(k) == 2 else k[0]]
            assert len(v) == int(row["n_sites"])
            close(st.mean(v), row["mean_llr"])
            close(-st.mean(v), row["mean_damage"])
            for col, q in zip(["q25", "median_llr", "q75"], st.quantiles(v, method="inclusive")):
                close(q, row[col])
    # 直接枚举所有跨组位点对，手算连续性、并列校正及 BH。
    tests = read("tests")
    assert len(tests) == 3
    assert {(t["group_a"], t["group_b"]) for t in tests} == {
        ("hotspot", "passenger"), ("hotspot", "nonhotspot"), ("nonhotspot", "passenger")}
    for row in tests:
        a, b = groups[row["group_a"]], groups[row["group_b"]]
        assert (len(a), len(b)) == (int(row["n_a"]), int(row["n_b"]))
        close(st.median(a) - st.median(b), row["median_diff"])
        n, pairs = len(a)+len(b), len(a)*len(b)
        u = sum((i > j) + 0.5*(i == j) for i in a for j in b)
        print(row["group_a"], row["group_b"], "前组更低的位点对数、总对数",
              sum(i < j for i in a for j in b), pairs)
        close(u, row["u_a"])
        close(2*u/pairs - 1, row["cliffs_delta"])
        penalty = sum(t**3-t for t in Counter(a+b).values())/(n*(n-1))
        variance = pairs*(n+1-penalty)/12
        z = max(0., abs(u-pairs/2) - .5) / math.sqrt(variance)
        close(math.erfc(z/math.sqrt(2)), row["p"])
    q = 1.
    for rank, row in enumerate(sorted(tests, key=lambda x: -float(x["p"]))):
        q = min(q, float(row["p"])*3/(3-rank))
        close(q, row["q"])
    with Image.open(ROOT / "results/figures/15_esm_distribution.png") as im:
        assert im.size == (2800, 1575)
        im.verify()
    print("核对通过。194 个残基，9 个基因，3 项 U、δ、p 与 BH q，参考行隔离，图像完整。")


if __name__ == "__main__":
    main()
