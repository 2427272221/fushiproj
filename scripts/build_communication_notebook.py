"""Build the review notebook for the completed LIANA task 10 run."""
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "notebooks" / "10_communication.ipynb"

def markdown(source):
    return {"cell_type": "markdown", "metadata": {}, "source": source.splitlines(keepends=True)}

def code(source):
    return {"cell_type": "code", "execution_count": None, "metadata": {},
            "outputs": [], "source": source.splitlines(keepends=True)}

cells = [
    markdown("""# 任务 10　细胞通讯推断

依照预先固定的任务 7 细胞大类和任务 10 信号清单，使用 LIANA 汇总三组配体–受体排序。全样本为 26 份，肿瘤池为 15 份，远端正常肺池为 11 份。样本级表达效应使用 10 对手术患者的肿瘤减正常中位差排序。活检参与肿瘤池描述，不进入配对。

通讯条目表示基于表达共现的潜在互作推断。LIANA 此处未运行置换检验，magnitude_rank 是多方法综合排序，不是显著性。配对表达分数也不是受体激活、蛋白互作或功能实验结果。
"""),
    code("""from pathlib import Path
import json
import pandas as pd
from IPython.display import display, Image

ROOT = Path.cwd()
if not (ROOT / "results" / "tables").exists():
    ROOT = ROOT.parent
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"
run = json.loads((TABLES / "10_run.json").read_text(encoding="utf-8"))
print("输入别名映射", run["gene_aliases"])
print("LIANA 版本", run["versions"]["liana"])
print("资源条目", run["resource_n"], "资源来源", run["resource_sources"])
print("方法参数", run["liana_parameters"])
display(pd.DataFrame(run["runs"]).T[["n_cells", "n_samples", "n_rows", "n_lr"]])
assert run["runs"]["all"]["n_cells"] == 96595
assert run["runs"]["tumor"]["n_cells"] == 54607
assert run["runs"]["normal"]["n_cells"] == 41988
assert run["runs"]["all"]["n_samples"] == 26
assert run["runs"]["tumor"]["n_samples"] == 15
assert run["runs"]["normal"]["n_samples"] == 11
"""),
    markdown("""## 大类与细胞覆盖

簇 0–22 按任务 7 定版映射到 16 类，簇 23–25 的 104 个细胞沿用既定规则排除。NK 与细胞毒 T 混合大类在主网络中保持原样。另用任务 8 的两支 NK 亚簇作辅助表达复核。
"""),
    code("""groups = pd.read_csv(TABLES / "10_groups.csv")
coverage = pd.read_csv(TABLES / "10_coverage.csv")
display(groups)
display(coverage.pivot(index="kind", columns="arm", values="cells").fillna(0).astype(int))
assert coverage.query("arm == 'normal'").cells.sum() == 41988
assert coverage.query("arm == 'tumor'").cells.sum() == 54607
"""),
    markdown("""## 预设信号

下表保留七类预设方向、LIANA 在池化组的名次状态、配对表达效应、可用患者对数及上升对数。复合物按必需亚基汇总。池化网络和样本级效应使用不同计算口径。
"""),
    code("""focus = pd.read_csv(TABLES / "10_focus.csv")
columns = ["family", "source", "target", "ligand", "receptor", "tumor_rank",
           "normal_rank", "paired_delta", "n_pairs", "pairs_up", "tumor_status", "normal_status"]
display(focus[columns].sort_values(["family", "paired_delta"], ascending=[True, False]))
print("预设方向数", len(focus), "家族数", focus.family.nunique())
assert len(focus) == 81 and focus.family.nunique() == 7
assert focus.family.isin(["TGFB", "CXCR3", "CCR5", "PD1", "NKG2A", "IL10", "VEGF"]).all()
"""),
    markdown("""## NK 亚型辅助复核

主网络的受体端是 NK/细胞毒 T 混合簇。此处以 HLA-E、B2M 和 KLRC1、KLRD1 表达复核两支任务 8 NK 亚簇。该辅助分数没有对应 LIANA 数据库名次。
"""),
    code("""nk = pd.read_csv(TABLES / "10_nk_subtypes.csv")
display(nk[["source", "target", "paired_delta", "n_pairs", "pairs_up",
            "all_score", "tumor_score", "normal_score"]])
display(pd.read_csv(TABLES / "10_complex_detection.csv"))
"""),
    markdown("""## 汇总网络名次

每组展示综合排序靠前的 12 个方向。并列名次可能多于 12 行。池化组细胞数不同，名次用于各自网络内部查看，组间比较使用样本级表达效应表。
"""),
    code("""for group in ["all", "tumor", "normal"]:
    network = pd.read_csv(TABLES / f"10_network_{group}.csv.gz")
    print(group, "方向条目", len(network), "不同配体受体对",
          network[["ligand", "receptor"]].drop_duplicates().shape[0])
    display(network.nsmallest(12, "magnitude_rank")[[
        "source", "target", "ligand", "receptor", "magnitude_rank", "rank_position"]])
"""),
    markdown("""## 图

热图的格子表示 LIANA 排序中通过表达门槛的方向条目数。点图展示预设信号的患者配对表达效应。点色标示肿瘤池和正常池检出状态。
"""),
    code("""display(Image(filename=str(FIGURES / "10_sender_receiver.png")))
display(Image(filename=str(FIGURES / "10_focus_effects.png")))
"""),
    markdown("""## 可复现运行

项目 WSL 环境中，依次运行以下入口以重建结果：

```bash
env OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 MPLBACKEND=Agg /root/.venvs/fushiproj-task10/bin/python -u scripts/communication_liana.py
env OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 MPLBACKEND=Agg /root/.venvs/fushiproj-task10/bin/python -u scripts/communication_effects.py
env MPLBACKEND=Agg /root/.venvs/fushiproj-task10/bin/python -u scripts/communication_figures.py
```

脚本在输入副本中将人类基因旧名 FIGF 映射为资源使用的 VEGFD，不改写原始 h5ad。分析参数、包版本和资源摘要记录在 results/tables/10_run.json。
"""),
]

for index, cell in enumerate(cells, start=1):
    cell["id"] = f"task10-{index:02d}"

notebook = {
    "cells": cells,
    "metadata": {
        "kernelspec": {"display_name": "Python 3 (task10)", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "version": "3.12.16"},
    },
    "nbformat": 4,
    "nbformat_minor": 5,
}
OUT.write_text(json.dumps(notebook, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
print(f"已生成 {OUT}")
