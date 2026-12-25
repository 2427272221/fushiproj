"""核对任务 12 的汇总结果。默认从本地计数复算，--public 只读公开汇总表。"""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from itertools import product
from math import isclose, isfinite, log
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
REPORT = ROOT / "notes/12_integrated_report.md"
TNK = "leiden_tnk_uncorrected_r0p8"
BROAD_HITS = {"3", "9", "7+15", "2+4+16", "8", "5", "18"}
TNK_HITS = {"1", "4", "5", "7", "8", "10"}
# 顺序与负责人选定的五组信号一致，CXCL10 和 CXCL9 各占一行。
FOCUS = [
    ("Treg", "IL10", "IL10RA_IL10RB", .1340, 10, 10),
    ("CD8_T", "CXCL10", "CXCR3", .1840, 9, 10),
    ("CD8_T", "CXCL9", "CXCR3", .1460, 8, 10),
    ("CD8_T", "CD274", "PDCD1", .0350, 9, 10),
    ("Endothelial", "VEGFA", "FLT1_KDR", .1658, 8, 9),
    ("NK_T_mixed", "HLA-E", "KLRC1_KLRD1", .0616, 8, 10),
]


def rows(name):
    path = TABLES / name
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def info(name):
    return json.loads((TABLES / name).read_text(encoding="utf-8-sig"))


def near(x, y, tol=1e-7):
    if not isclose(float(x), float(y), abs_tol=tol, rel_tol=0):
        raise ValueError(f"数值核对失败 {x} 与 {y}")


def exact_p(delta):
    # 符号秩检验。去零后穷举 2^n 种符号，以二倍平均秩避免半秩舍入。
    values = [x for x in delta if x != 0]
    a = [abs(x) for x in values]
    ranks = [2 * sum(u < v for u in a) + a.count(v) + 1 for v in a]
    obs = abs(sum(r if x > 0 else -r for r, x in zip(ranks, values)))
    return sum(abs(sum(s*r for s, r in zip(signs, ranks))) >= obs
               for signs in product([-1, 1], repeat=len(a))) / (2 ** len(a))


def bh(ps):
    q, last = {}, 1.0
    for i, key in enumerate(sorted(ps, key=ps.get, reverse=True)):
        last = min(last, ps[key] * len(ps) / (len(ps) - i))
        q[key] = last
    return q


def transform(counts):
    p = {k: n / sum(counts.values()) for k, n in counts.items()}
    half = min(x for x in p.values() if x > 0) / 2
    scale = 1 - sum(x == 0 for x in p.values()) * half
    fixed = {k: v * scale if v else half for k, v in p.items()}
    near(sum(fixed.values()), 1, 1e-12)
    center = mean(log(x) for x in fixed.values())
    return p, {k: log(v) - center for k, v in fixed.items()}


def paired(samples, pairs, counts, family, size):
    # 从各样本计数重建完整 CLR 向量，亚簇 12 排除后重新替零。
    assert set(counts) == set(samples)
    assert all(len(v) == size for v in counts.values())
    raw, clr = {}, {}
    for sample, numbers in counts.items():
        raw[sample], clr[sample] = transform(numbers)
    tnk = family == "tnk"
    key = "cluster" if tnk else "clusters"
    if tnk:
        source = [r for r in rows("08_paired_clr_excluding_7.csv") if r["resolution_key"] == TNK]
    else:
        source = [r for r in rows("07_paired.csv") if r["level"] == family]
        sens = {r[key]: r for r in rows("07_sensitivity.csv") if r["level"] == family}
    assert len(source) == len({r[key] for r in source}) == size
    ps, robust = {}, set()
    for r in source:
        k = r[key]
        d = [clr[t][k] - clr[n][k] for n, t in pairs]
        ps[k] = exact_p(d)
        for arm, field in [(0, "normal_median_pct"), (1, "tumor_median_pct")]:
            near(100 * median(raw[p[arm]][k] for p in pairs), r[field])
        near(median(d), r["median_delta_clr_tumor_minus_normal" if tnk else "clr_effect"])
        near(sum(x > 0 for x in d), r["n_pairs_positive_clr" if tnk else "n_up_clr"])
        if tnk:
            near(ps[k], r["p_value"])
            assert int(r["bh_family_size"]) == size
        else:
            near(100 * median(raw[t][k] - raw[n][k] for n, t in pairs), r["paired_median_pp"])
            # A 含活检，B 仅限手术。这里只核对敏感性效应和方向。
            for arm, origins in [("A", ["tLung", "tL/B"]), ("B", ["tLung"])]:
                effect = median(clr[s][k] for s, o in samples.items() if o in origins)
                effect -= median(clr[s][k] for s, o in samples.items() if o == "nLung")
                near(effect, sens[k][arm + "_clr_effect"])
    qs = bh(ps)
    for r in source:
        k = r[key]
        near(qs[k], r["q_bh"])
        passed = qs[k] < .05
        if not tnk:
            passed &= all(float(r["clr_effect"]) * float(sens[k][arm + "_clr_effect"]) > 0 for arm in "AB")
            assert passed == (sens[k]["meets_rule"] == "True")
            assert (passed and family == "broad") == (r["robust_primary"] == "True")
        if passed:
            robust.add(k)
    print(f"{family}  配对 {len(pairs)}  家族 {size}  达标 {len(robust)}  已核对全部配对效应和 BH q")
    return robust


def check_broad(public):
    # 公开表只包含类别汇总。与任务 10 独立保存的 16 类映射比对，再由 q 和三套方向复核判据。
    effects = rows("12_broad_effects.csv")
    labels = {r["clusters"].replace(",", "+"): r["label"] for r in rows("10_groups.csv")}
    assert len(effects) == len(labels) == 16
    assert {r["clusters"]: r["cell_type"] for r in effects} == labels
    assert sorted(int(k) for group in labels for k in group.split("+")) == list(range(23))
    fields = {"clusters", "cell_type", "paired_median_pp", "ci_low_pp", "ci_high_pp",
              "clr_effect", "q_bh", "robust_primary", "A_clr_effect", "B_clr_effect"}
    hits, borderline = set(), {}
    for r in effects:
        assert set(r) == fields
        k = r["clusters"]
        lo, pp, hi = (float(r[f]) for f in ("ci_low_pp", "paired_median_pp", "ci_high_pp"))
        assert -100 <= lo <= pp <= hi <= 100
        q = float(r["q_bh"])
        assert 0 <= q <= 1
        d, a, b = (float(r[f]) for f in ("clr_effect", "A_clr_effect", "B_clr_effect"))
        assert all(isfinite(x) for x in (d, a, b))
        passed = q < .05 and d*a > 0 and d*b > 0
        assert str(passed) == r["robust_primary"]
        if passed:
            hits.add(k)
            sign = 1 if k in {"9", "7+15", "5"} else -1
            assert pp*sign > 0 and d*sign > 0
        # 原始比例差区间未跨零，但 CLR 配对检验未通过 BH 校正，不能列为稳健候选。
        if q >= .05 and (hi < 0 or lo > 0):
            assert hi < 0 and max(d, a, b) < 0
            borderline[r["cell_type"]] = q
    assert hits == BROAD_HITS
    assert set(borderline) == {"气道上皮", "内皮细胞"}
    near(borderline["气道上皮"], .0659722222222222)
    near(borderline["内皮细胞"], .0546875)
    print("组成  16 大类，7 项稳健候选。气道上皮 q = 0.06597、内皮 q = 0.05469，均未过 0.05")
    if public:
        return

    # 完整模式同时追溯图表所用的每一列，含比例差区间和两项敏感性效应。
    paired_table = {r["clusters"]: r for r in rows("07_paired.csv") if r["level"] == "broad"}
    sensitivity = {r["clusters"]: r for r in rows("07_sensitivity.csv") if r["level"] == "broad"}
    assert paired_table.keys() == sensitivity.keys() == labels.keys()
    for r in effects:
        k = r["clusters"]
        for field in fields:
            source = sensitivity if field in {"A_clr_effect", "B_clr_effect"} else paired_table
            assert r[field] == source[k][field], f"大类 {k} 的 {field} 与定版表不符"
    print("汇总表  16 行 × 10 列与配对及敏感性定版表逐项一致")


def check_tnk():
    # 仅用亚簇层面的公开汇总复核分母、方向与 BH，无需样本身份和配对表。
    labels = rows("08_subcluster_annotations.csv")
    sizes = {r["cluster"]: int(r["n_cells"]) for r in labels}
    assert len(labels) == len(sizes) == 13 and sum(sizes.values()) == 39861
    assert sizes["12"] == 7 and sizes["7"] == 3086
    assert "NK" in next(r["label"] for r in labels if r["cluster"] == "7")
    dest = [r for r in rows("08_original_cluster3_destinations.csv")
            if r["resolution"] == "0.8" and r["space"] == "uncorrected"]
    assert {r["cluster"]: int(r["cluster_n_cells"]) for r in dest} == sizes
    original = {r["cluster"]: int(r["original_cluster3_n"]) for r in dest}
    assert (sum(original.values()), original["1"]+original["7"], original["4"]) == (10043, 7643, 1120)
    source = [r for r in rows("08_paired_clr_excluding_7.csv") if r["resolution_key"] == TNK]
    assert len(source) == 12 and {r["cluster"] for r in source} == sizes.keys() - {"12"}
    qs = bh({r["cluster"]: float(r["p_value"]) for r in source})
    assert {k for k, q in qs.items() if q < .05} == TNK_HITS
    for r in source:
        k = r["cluster"]
        assert (int(r["n_pairs"]), int(r["n_samples_used"]), int(r["bh_family_size"])) == (10, 20, 12)
        assert int(r["n_tnk_included"]) == sum(sizes.values()) - sizes["12"] == 39854
        near(qs[k], r["q_bh"])
        if k in TNK_HITS:
            up = {"1": 0, "4": 0, "7": 0, "8": 10, "5": 9, "10": 9}[k]
            assert int(r["n_pairs_positive_clr"]) == up
            assert (float(r["median_delta_clr_tumor_minus_normal"]) > 0) == (up > 5)
    print("T/NK  39,861 → 39,854。排除亚簇 12 的 7 个细胞，保留 NK 亚簇 7 的 3,086 个细胞")
    print("原簇 3  两支 NK 7,643，细胞毒 T 1,120。12 个亚簇中 6 项 BH q < 0.05")


def check_atlas(public=False):
    qc = {r["stage"]: int(r["n_cells"]) for r in rows("02_qc_filter_summary.csv")}
    assert [qc[k] for k in ("before_qc", "pass_three_thresholds", "after_all_filters")] == [100217,96984,96699]
    annot = rows("06_cluster_annotations.csv")
    assert len(annot) == 26 and sum(int(r["n_cells"]) for r in annot) == 96699
    assert sum(int(r["n_cells"]) for r in annot if r["include_in_major_stats"] == "True") == 96595
    for name, expected in [
        ("06_initial_agreement_summary.csv", [(91273, 96595), (91273, 94863)]),
        ("06_agreement_summary.csv", [(83511, 96595), (83511, 84820)]),
    ]:
        summary = rows(name)[:2]
        assert [(int(r["n_matched"]), int(r["n_cells"])) for r in summary] == expected
        for r, (matched, total) in zip(summary, expected):
            near(r["agreement_pct"], 100 * matched / total)
    print("图谱  100,217 → 96,984 → 96,699  常规簇 96,595")
    print("初版内部对照  91,273/96,595 = 94.49%，91,273/94,863 = 96.22%")
    print("混合簇修订后  83,511/96,595 = 86.45%，83,511/84,820 = 98.46%")
    check_broad(public)
    check_tnk()
    if public:
        return

    sample_rows = rows("07_samples.csv")
    samples = {r["sample"]: r["origin"] for r in sample_rows}
    assert Counter(samples.values()) == {"nLung":11, "tLung":11, "tL/B":4}
    ids = {r["sample"]:r["patient"] for r in sample_rows}
    assert len(set(ids.values())) == 16
    pairs = [(r["normal"], r["tumor"]) for r in rows("07_patient_pairs.csv")]
    keep = {s for pair in pairs for s in pair}
    assert len(pairs) == 10 and len(keep) == 20 and len({ids[n] for n,t in pairs}) == 10
    assert all(ids[n] == ids[t] and samples[n] == "nLung" and samples[t] == "tLung" for n,t in pairs)
    denominators = {r["sample"]:int(r["n_cells"]) for r in sample_rows}
    assert sum(denominators.values()) == 96595 and sum(denominators[s] for s in keep) == 77858
    print("队列  16 人 26 份  10 对手术样本 77,858 个细胞")
    counts = defaultdict(lambda: defaultdict(dict))
    for r in rows("07_sample_proportions.csv"):
        counts[r["level"]][r["sample"]][r["clusters"]] = int(r["count"])
    for family in ("broad","cluster"):
        assert {s:sum(c.values()) for s,c in counts[family].items()} == denominators
    assert paired(samples,pairs,counts["broad"],"broad",16) == BROAD_HITS
    assert paired(samples,pairs,counts["cluster"],"cluster",23) == {"2","3","5","7","9","15","17","18","21"}
    sub = defaultdict(dict)
    for r in rows("08_sample_composition.csv"):
        if r["resolution_key"] == TNK:
            sub[r["sample"]][r["cluster"]] = int(r["count"])
    assert sum(sum(c.values()) for c in sub.values()) == 39861
    excluded = sum(c.pop("12") for c in sub.values())
    assert excluded == 7 and sum(c["7"] for c in sub.values()) == 3086
    assert sum(sum(sub[s].values()) for s in keep) == 33592
    print("T/NK  配对样本保留 33,592 个细胞")
    assert paired(samples,pairs,sub,"tnk",12) == TNK_HITS
    print("本地已从计数复算 16 + 23 + 12 = 51 项配对效应及各家族 BH q")


def focus_rows():
    signals = rows("10_focus.csv")
    lookup = {(r["target"],r["ligand"],r["receptor"]):r for r in signals if r["source"] == "Macrophage"}
    selected = []
    for target, lig, rec, delta, up, total in FOCUS:
        r = lookup[target,lig,rec]
        near(r["paired_delta"],delta,.00005)
        assert (int(r["pairs_up"]), int(r["n_pairs"])) == (up,total)
        assert r["arm_coverage"] == ("both" if lig == "HLA-E" else "tumor_only")
        selected.append(r)
    assert Counter(r["family"] for r in selected) == {"IL10":1, "CXCR3":2, "PD1":1, "VEGF":1, "NKG2A":1}
    for prefix in ("TGFB","CCL5"):
        negative = [r for r in signals if r["ligand"].startswith(prefix)]
        assert negative and all(r["arm_coverage"] == "neither" and not r["all_rank"] for r in negative)
        assert all(r[f"{arm}_status"] == "below_expression_gate" for r in negative for arm in ("all","tumor","normal"))
        if prefix == "CCL5":
            assert all(r["receptor"] == "CCR5" for r in negative)
    return selected


def check_states():
    d = info("09_trajectory_summary.json")
    assert (d["main"]["n"],d["strict"]["n"]) == (14229,9325)
    near(d["main"]["same_rho"],.994,.0005)
    near(d["main"]["opposite_rho"],.756,.0005)
    pct = rows("09_paired_summary.csv")[0]
    for field in pct:
        near(pct[field],d["paired"][field])
    near(pct["median_delta"],-.120,.0005)
    near(pct["p"],.02734375)
    assert (int(pct["n_pairs"]),int(pct["n_up"])) == (10,2)
    marks = {r["gene"]:r for r in rows("09_marker_sensitivity.csv")}
    plotted = {"GZMK":-.481, "GZMB":.366, "ZNF683":.014, "ITGA1":-.100,
               "LAG3":-.075, "PDCD1":-.100, "HAVCR2":.098, "TOX":-.059}
    for gene, rho in plotted.items():
        near(marks[gene]["main_rho"], rho, .0005)
    near(marks["GZMB"]["strict_rho"],.390,.0005)
    trends = rows("09_marker_trends.csv")
    balanced = rows("09_marker_trends_sample_balanced.csv")
    assert len(trends) == len(balanced) == 20 and sum(int(r["n"]) for r in trends) == 14229
    for i, (a, b) in enumerate(zip(trends, balanced)):
        assert int(a["quantile"]) == int(b["quantile"]) == i
        near(a["dpt"], b["dpt"])
        assert all(0 <= float(r[gene]) < float("inf") for r in (a,b) for gene in plotted)
    print("CD8  14,229 / 9,325  配对差 -0.120  p = 0.02734")
    run = info("10_run.json")
    assert run["liana_parameters"]["n_perms"] is None
    assert [run["runs"][k]["n_rows"] for k in ("all","tumor","normal")] == [47677,47669,43757]
    co = next(r for r in rows("10_complex_detection.csv") if r["group"]=="all" and r["complex"]=="IL10RA_IL10RB" and r["kind"]=="Treg")
    assert (int(co["co_detected"]),int(co["cells"])) == (140,3382)
    print(f"通讯  5 组信号共 {len(focus_rows())} 行，CXCL9 和 CXCL10 同属 CXCR3 组")
    print(f"IL10  10/10 对上升，Treg 双受体亚基共检出 140/3,382 = {140/3382:.2%}")
    print("TGFB 与 CCL5–CCR5 未过表达门槛。LIANA 未运行置换检验")


def check_space():
    split = rows("11_gene_split.csv.gz")
    assert Counter(r["role"] for r in split) == {"train":9809,"marker":30,"random":1731}
    genes = rows("11_heldout_genes.csv.gz")
    assert {(r["gene"],r["role"]) for r in genes} == {(r["gene"],r["role"]) for r in split if r["role"]!="train"}
    for metric,expected in [("raw_spearman",.589),("depth_only_spearman",.587),("per10k_spearman",.111)]:
        near(median(float(r[metric]) for r in genes if r["role"]=="random"),expected,.0005)
    marks = {r["gene"]:r for r in genes}
    marker_table = rows("11_heldout_markers.csv")
    assert len(marker_table) == 30
    assert {r["gene"]: r for r in marker_table} == {r["gene"]: r for r in genes if r["role"] == "marker"}
    for gene, value in {"KRT19":.592, "EPCAM":.476, "MARCO":.266, "CD79A":.298, "MS4A1":.009,
                        "FOXP3":.124, "GNLY":-.040, "KLRD1":.089}.items():
        near(marks[gene]["per10k_spearman"],value,.0005)
    depth = {r["focal"]:r for r in rows("11_depth_sensitivity.csv") if r["stage"]=="full" and r["scale"]=="neighbor"}
    for k, before, after in [("Treg",.114,-.005),("NK_T_mixed",.448,.233)]:
        near(depth[k]["spearman"],before,.0005)
        near(depth[k]["partial_spearman"],after,.0005)
    print("空间  留出 1,731 + 30  原始 / 深度 / 归一化相关中位数 0.589 / 0.587 / 0.111")
    print("上皮邻域  Treg 相关 0.114 → −0.005，无法验证 IL10 互作")
    coords = {r["spot_id"]:(int(r["array_row"]),int(r["array_col"])) for r in rows("11_coordinates.csv")}
    assert len(coords) == len(set(coords.values())) == 3858
    regions = []
    for stage in ("full","validation"):
        weights = rows(f"11_weights_{stage}.csv.gz")
        assert len(weights) == 3858 and {r["spot_id"] for r in weights} == set(coords)
        for row in weights:
            v = [float(a) for k,a in row.items() if k!="spot_id"]
            assert len(v)==16 and min(v)>=0
            near(sum(v),1,2.1e-12)
        # 由权重与阵列坐标独立重建前 10% 六邻接连通区，比较成员集合。
        top = sorted(weights,key=lambda r:float(r["B_lineage"]),reverse=True)[:386]
        left = {coords[r["spot_id"]] for r in top}
        parts = []
        while left:
            stack = [left.pop()]
            part = set()
            while stack:
                x,y = stack.pop()
                part.add((x,y))
                for u,v in [(0,2),(0,-2),(1,1),(1,-1),(-1,1),(-1,-1)]:
                    point = (x+u,y+v)
                    if point in left:
                        stack.append(point)
                        left.remove(point)
            parts.append(part)
        region = max(parts,key=len)
        assert region == {coords[r["spot_id"]] for r in rows(f"11_b_membership_{stage}.csv") if r["region_id"]=="1"}
        regions.append(region)
    a,b = regions
    assert [len(a),len(b),len(a & b),len(a | b)] == [141,142,137,146]
    region = rows("11_b_regions_validation.csv")[0]
    for gene, n in (("CD79A",100),("MS4A1",17)):
        assert int(region[gene+"_positive"]) == n
        near(n/len(b),region[gene+"_fraction"])
        near((int(marks[gene]["detected_spots"])-n)/(len(coords)-len(b)),region[gene+"_rest_fraction"])
    print("两套权重各 3,858 × 16  行和及非负性通过  最大区 141 / 142  交集 137  CD79A 100 / 142")


def validate(public=False):
    if not __debug__:
        raise RuntimeError("核验需要开启 Python 断言")
    if public:
        print("公开模式  仅复核汇总表、图表输入及空间结果，不复算患者配对")
    elif not (TABLES / "07_samples.csv").is_file():
        raise FileNotFoundError("完整复算需要本地任务 7 配对与计数表。仅复核公开结果请使用 --public")
    check_atlas(public)
    check_states()
    check_space()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--public", action="store_true", help="只核对公开结果，无需本地任务 7 表")
    validate(public=parser.parse_args().public)
