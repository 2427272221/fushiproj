<div align="center">

# 🧬 肺腺癌单细胞与空间转录组肿瘤微环境图谱

**Single-cell & Spatial Transcriptomics Atlas of the Lung Adenocarcinoma Tumor Microenvironment**

[![Python](https://img.shields.io/badge/Python-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![Scanpy](https://img.shields.io/badge/Scanpy-1.12.5-FF7F0E?style=flat-square)](https://scanpy.readthedocs.io/)
[![Squidpy](https://img.shields.io/badge/Squidpy-1.8.2-6A5ACD?style=flat-square)](https://squidpy.readthedocs.io/)
[![AnnData](https://img.shields.io/badge/AnnData-0.13.5-2C9CBF?style=flat-square)](https://anndata.readthedocs.io/)
[![Data](https://img.shields.io/badge/Data-GSE131907%20%2B%2010x%20Visium-2C9CBF?style=flat-square)](#-数据来源)
[![Cells](https://img.shields.io/badge/Cells-96%2C699-2C9CBF?style=flat-square)](#-关键数字)
[![Patients](https://img.shields.io/badge/Patients-16%20%C2%B7%2010%20paired-2C9CBF?style=flat-square)](#-关键数字)

**[打开交互图谱](https://2427272221.github.io/lung-immune-atlas/)** · **[证据分级与阴性结果](https://2427272221.github.io/lung-immune-atlas/?view=evidence)** · [配对组成](https://2427272221.github.io/lung-immune-atlas/?view=compare) · [通讯](https://2427272221.github.io/lung-immune-atlas/?view=chord) · [空间对照](https://2427272221.github.io/lung-immune-atlas/?view=space)

pub.kk · 更新至 38C · 55 条结论 · 26 条阴性结果与限制

任务 12 阶段材料　[整合报告 PDF · 12 页](output/pdf/12_integrated_report.pdf) · [答辩摘要 PDF · 1 页](output/pdf/12_defense_summary.pdf) · [报告原文](notes/12_integrated_report.md) · [摘要原文](notes/12_defense_summary.md) · [16 类效应表](results/tables/12_broad_effects.csv)

[研究问题](#-研究问题) · [方法学贡献与最新复核](#方法学贡献与最新复核) · [关键数字](#-关键数字) · [核心发现](#-核心发现) · [分析链路](#-分析链路) · [任务索引](#-任务索引) · [复现](#-复现) · [局限性](#️-局限性与证据边界)

</div>

---

## ❓ 研究问题

> **肿瘤组织相对配对正常组织，免疫构成发生了什么可信的偏移？**

**两批肺腺癌样本给出一致方向。** 以患者为配对单位，按 Treg、NK、B 谱系和其余细胞四组分做中心化对数比（CLR）分析。原队列 10 对和独立队列 23 对中，Treg 与 B 谱系相对富集，NK 相对减少。独立队列三项目标各有 22/23 对同向，三项经 Benjamini-Hochberg（BH）校正后 q 均小于 0.05。[查看配对复核](notes/14_replication.md)

组织 RNA 与蛋白支持细胞毒相关信号偏低、调节性相对细胞毒信号偏高。CPTAC 替代蛋白差分在 77/81 对中升高，但两侧信号在 80/81 对中同时降低。**差分升高可以来自细胞毒一侧降得更多。** 这些结果无法给出 Treg 或 NK 的绝对数量，也不能证明抑制机制。

按 28A 口径，A 级仅有上述两个部分重叠的跨队列、跨组学方向。B 级含同层复现、有边界的阴性检验和技术记录。C 级含待验证的机制、身份和无法判定的命题。[证据页](https://2427272221.github.io/lung-immune-atlas/?view=evidence)可按等级、编号或关键词查阅。选择「只看新增」可查看 E46–E55 和 N23–N26。

## 方法学贡献与最新复核

### E43 · 两个问题分别检验（34A，B 级）

| 问题 | 怎么检验 | 结果与适用范围 |
|---|---|---|
| 换一套注释，组成结论还能保留吗？ | 将候选注释分歧转成标签转移概率。两队列各设 8 种情景，每种重抽 10,000 轮，逐轮重算患者配对 ΔCLR 和三项目标的 BH q。 | 16 万轮均保留三个方向和 q < 0.05，效应幅度仍会变。患者固定，第二队列沿用第一队列的矩阵。100% 是条件模拟保留率，无法排除共同错标。 |
| 通讯检验没有发现，现有样本能过线吗？ | 对双侧中位差符号翻转检验，先按有效配对数求各方向的最小可达 p，再计入零差结构，对 81 项下界联合做 BH。 | 最乐观的 q 下界从约 0.0767 收紧至 0.0873。实际 7 项名义显著，最小 q 为 0.312，0/81 通过校正。现有设计无法过线，不能排除真实差异。 |

这套双框架把既有统计方法用于两项可复核的判断。第一项量化给定注释扰动对结论的影响，第二项区分检验分辨率和检出功效。在 81 项中只有一个方向达到理论最小 p、其余 p 均为 1 时，最早在理想的 22 对时可能过线，所需样本量仍取决于目标效应、缺测和零差。

### E44 · 融合准确率 96.55%，保留 Harmony（34B，B 级）

在 16 名患者中按患者分 4 折留出，用近邻投票核对作者八类标签。按 96,699 个细胞加权，微调 Geneformer 与 Harmony 等权融合为 **96.55%**，Harmony 为 **96.39%**。增幅为 0.158 个百分点，低于预设的 1 个百分点描述阈值。患者等权差为 +0.156 个百分点，重抽的 95% 区间为 −0.481 至 +0.733 个百分点。NK 召回率从 90.74% 降至 89.32%。

Harmony 已在含留出患者的全体无标签数据上拟合。这次比较不能替代独立外部验证，图谱继续沿用原有的 30 PC + Harmony 空间及原注释。

### E45 · B 谱系变化方向为何相反（34C，基线解释为 C 级）

| 队列 | 正常占比中位数 | 肿瘤占比中位数 | 患者内肿瘤减正常的中位数 |
|---|---:|---:|---:|
| 肺腺癌，10 对 | 1.18% | 6.15% | +4.76 个百分点 |
| 结直肠癌，10 对 | 32.09% | 6.17% | −25.43 个百分点 |

分母是各样本回收并纳入分析的细胞。末列先逐对相减再取中位数，与跨癌种表的 ΔCLR 分开判读。正常侧中位数相差 30.91 个百分点。肿瘤侧中位数接近，肺减结直肠的差为 −0.017 个百分点，95% 区间为 −11.10 至 +5.61，q 为 0.529，无法认定等效。

两队列的 CXCL13 表达均有 10/10 对上升，单凭这一方向无法解释 B 谱系占比的相反变化。正常基线提供一种候选解释。癌种、器官、取材、技术和注释与队列来源交织，现有数据无法确认募集机制、绝对数量变化或成熟三级淋巴结构（TLS）。

## 📊 关键数字

| 指标 | 结果 | 说明 |
|---|---|---|
| 样本 | 26 个样本 · 16 位患者 | 10 对肿瘤–正常配对，统计以患者为单位 |
| 细胞 | **96,699 / 100,217** | 质控后保留；3,000 个 seurat_v3 高变基因，30 PC + Harmony |
| 注释 | 26 簇中有 23 个常规簇归入 16 大类 | 初版注释与作者标签一致率为 91,273/96,595（94.49%），再排除增殖簇后为 91,273/94,863（96.22%） |
| 组成分析 | **16 类中 7 类达到稳健判据** | 10 对手术样本共 77,858 个细胞。配对 CLR 检验 BH q < 0.05，且与含活检、仅手术两套敏感性比较同向 |
| T/NK 亚群 | 13 簇中纳入 12 簇 | 只排除亚簇 12 的 7 个细胞。全队列纳入 39,854 个 T/NK 细胞，配对样本纳入 33,592 个，比例按各样本的 T/NK 子集计算 |
| 空间分析 | 肺鳞癌片 3,858 个点 · B 谱系聚集区 142 个点 | 其中 100 个点检出 CD79A，仅列作 TLS 候选区。肺腺癌片另作对照 |

<div align="center">

<img src="results/figures/06_annotation_umap.png" width="72%" alt="Annotation UMAP" />

*任务 6 的 26 簇注释 UMAP 保留 3 个待复核小簇。逐簇证据见[标记复核表](results/tables/06_markers_review.md)与[一致率报告](notes/06_agreement.md)。*

</div>

## 🔍 核心发现

- **配对组成**　在 16 个大类中，肿瘤上皮（工作注释）、B 谱系和 Treg 的相对占比升高，AT1、NK/细胞毒 T 混合簇、巨噬细胞和炎症单核细胞的相对占比降低。炎症单核细胞的方向与预设相反。各类的配对差、区间与 q 值见[效应表](results/tables/12_broad_effects.csv)。
- **混合簇拆分**　原簇 3 的细胞中，76.10% 进入两支 NK，11.15% 进入细胞毒 T。以 T/NK 子集为参照，两支 NK 和细胞毒 T 的 CLR 在 **10/10 对**中下降，Treg 在 **10/10 对**中上升。Trm 样 CD8 在 9/10 对中上升，稀有的先天淋巴细胞样群仍待确认。
- **拟时序**　数据不支持单一的「效应 → 耗竭」轨迹。该轴更像细胞毒成熟梯度，耗竭标记不一致。相对状态排序无法确定真实时间或分化谱系。
- **细胞通讯**　巨噬细胞到 Treg 的 IL10 表达分数在 10/10 对中升高，但 Treg 双受体亚基共检出率仅 4.14%。TGFB 和 CCL5–CCR5 未过表达门槛。LIANA 排名之外，另对表达分数做了置换检验。七个展示方向在肿瘤池内均富集，患者配对差异均未通过 81 项校正（E43）。尚不能确认信号传递。
- **空间定位**　同一张肺鳞癌切片上，两套模型的 B 谱系最大聚集区分别含 141 和 142 个点，重合 137 个，仍需病理复核。Treg 与上皮邻域的相关在深度校正后降至 −0.005，缺乏邻近证据，也不能验证巨噬细胞与 Treg 的 IL10 互作。NK 混合群的校正相关为 0.233，留出标记方向不一致。
- **空间复核与治疗应答**　巨噬与邻域 Treg 的校正相关在肺鳞癌片为 0.308，在肺腺癌片为 0.024。每种病理各一张，强度未复现。另在 16 例治疗前 NSCLC 样本中，七基因分数的应答 AUC 为 0.527，95% 区间为 0.200 至 0.855。未见对 CD274 的增益，无未治疗对照，无法估计治疗获益。

<div align="center">

<img src="results/figures/11_weights_he.png" width="72%" alt="Spatial deconvolution weights vs H&E" />

*Visium 解卷积权重与 H&E 对照（任务 11）。切片为肺鳞癌、参考为肺腺癌，空间部分定位为探索性分析。*

</div>

## 🛤️ 分析链路

```mermaid
%%{init: {'theme':'dark','themeVariables':{'primaryColor':'#1a1b27','primaryTextColor':'#c0caf5','primaryBorderColor':'#2C9CBF','lineColor':'#7aa2f7'}}}%%
flowchart LR
    A["GSE131907<br/>100,217 cells"] --> B["QC<br/>96,699 retained"]
    B --> C["HVG 3,000 · PCA 30<br/>Harmony integration"]
    C --> D["Leiden clustering<br/>26 clusters"]
    D --> E["Annotation<br/>16 major types"]
    E --> F["Paired composition<br/>CLR + BH correction"]
    E --> G["T/NK subclustering<br/>pseudotime · LIANA"]
    E --> H["Visium deconvolution<br/>3,858 spots"]
    F --> I["7 robust changes"]
    G --> J["Treg ↑ · NK ↓"]
    H --> K["TLS candidate region"]
```

## 🗂️ 任务索引

以下链接指向仓库中的公开材料。后续阶段的汇总、未通过检验的结果和适用范围集中在[证据页](https://2427272221.github.io/lung-immune-atlas/?view=evidence)。

| 任务 | 内容 | 入口 |
|---|---|---|
| 0–2 | 环境、数据探查与质控 | [02_qc.ipynb](notebooks/02_qc.ipynb) · [决策记录](notes/decisions.md) |
| 3 | 标准化与高变基因（seurat_v3，3,000 HVG） | [03_normalize_hvg.ipynb](notebooks/03_normalize_hvg.ipynb) |
| 4 | PCA 与批次校正对比（定版 30 PC + Harmony） | [04_pca_batch.ipynb](notebooks/04_pca_batch.ipynb) |
| 5 | Leiden 聚类三档对比（定版分辨率 0.8，26 簇） | [05_clustering.ipynb](notebooks/05_clustering.ipynb) |
| 6 | 人工注释与作者标签对照（双分母一致率） | [06_annotation.ipynb](notebooks/06_annotation.ipynb) · [一致率报告](notes/06_agreement.md) |
| 7 | 患者配对组成统计（CLR + BH，7 项稳健） | [大类效应表](results/tables/12_broad_effects.csv) · [决策记录](notes/decisions.md) |
| 8 | T/NK 亚聚类（13 簇，混合簇拆分） | [08_tnk_subcluster.ipynb](notebooks/08_tnk_subcluster.ipynb) · [定版报告](notes/08_annotation_review.md) |
| 9 | CD8 拟时序（阴性结果） | [09_cd8_pseudotime.ipynb](notebooks/09_cd8_pseudotime.ipynb) · [报告](notes/09_cd8_trajectory.md) |
| 10 | LIANA 细胞通讯（潜在互作证据） | [10_communication.ipynb](notebooks/10_communication.ipynb) · [报告](notes/10_communication.md) |
| 11 | Visium 空间解卷积与邻域分析 | [11_spatial_deconv.ipynb](notebooks/11_spatial_deconv.ipynb) · [报告](notes/11_spatial.md) |
| 12 | 整合报告、答辩摘要和复核 | [报告](notes/12_integrated_report.md) · [摘要](notes/12_defense_summary.md) · [核验脚本](scripts/validate_integrated_report.py) |
| 13 | TLS、ILC 与机制图证据复核 | [任务13记录](notes/13_tls_ilc.md) · [机制图](results/figures/13_mechanism.png) · [核验脚本](scripts/task13_mechanism.py) |
| 14 | 独立肺腺癌队列复核 | [配对组成](notes/14_replication.md) |
| 15 | 蛋白语言模型对变异的排序 | [ESM2 评估](notes/15_esm.md) |
| 16 | 巨噬细胞亚群与配体来源、Harmony 校正和参数敏感性 | [任务 16 报告](notes/16_macrophage_benchmark.md) · [敏感性总图](results/figures/16c_sensitivity.png) · [核验脚本](scripts/task16_validate.py) |
| 17 | 组织 RNA、突变和生存分析 | [TCGA-LUAD](notes/17_tcga_bridge.md) |
| 18–20 | 交互图谱与表征比较 | [图谱说明](notes/18_atlas.md) · [冻结表征](notes/19_foundation.md) |
| 21–33 | 后续复核、证据分级与图谱迭代 | [分级、阴性结果和跨队列对照](https://2427272221.github.io/lung-immune-atlas/?view=evidence) |
| 34A–34C | 注释敏感性与检验下界、融合、正常基线 | [方法与数字](#方法学贡献与最新复核) · [证据页 E43–E45](https://2427272221.github.io/lung-immune-atlas/?view=evidence) |
| 37A–38C | 共识与批次处理、独立复核、空间和通讯方法比较、质控敏感性 | [证据页「只看新增」](https://2427272221.github.io/lung-immune-atlas/?view=evidence) |

## 🖼️ 图集精选

<table>
<tr>
<td align="center" width="50%"><img src="results/figures/06_marker_dotplot.png" width="100%" alt="Marker dotplot"/><br/><sub>16 大类标记基因点图（任务 6）</sub></td>
<td align="center" width="50%"><img src="results/figures/08_tnk_umap_uncorrected_r0p8.png" width="100%" alt="T/NK subcluster UMAP"/><br/><sub>T/NK 亚聚类 13 簇（任务 8）</sub></td>
</tr>
<tr>
<td align="center"><img src="results/figures/10_sender_receiver.png" width="100%" alt="Communication sender receiver"/><br/><sub>LIANA 通讯发送–接收概览（任务 10）</sub></td>
<td align="center"><img src="results/figures/11_focus_regions.png" width="100%" alt="Spatial focus regions"/><br/><sub>空间重点区域与 B 谱系聚集区（任务 11）</sub></td>
</tr>
</table>

## 🧪 方法严谨性

- **以患者为单位**　每人贡献一组配对结果。增加细胞数有助于辨别亚群，不能增加独立患者数。
- **区分两个分母**　16 类组成和跨队列四组分的 CLR 参照不同。原始比例差用百分点表示，所有占比均受组织取材、解离和细胞回收影响。
- **分开校正**　全图谱大类、常规簇、T/NK 亚簇与跨队列目标各自构成检验家族。通讯 81 项的分辨率限制只针对所用的双侧中位差符号翻转检验。
- **稳健性判据**　主分析用 10 对手术样本。含活检和仅手术的两套敏感性比较只核对方向。旧版 15 类结果已查看，16 类复算不构成独立预注册。
- **保留决策和阴性结果**　[决策记录](notes/decisions.md)说明参数取舍。证据页将未过门槛、区间跨零、未复现和无法判定的问题分开呈现。

## 📁 仓库结构

```text
lung-immune-atlas/
├── docs/                 GitHub Pages 图谱、证据与静态资源
├── notebooks/            任务 01–11 的分析记录，07_composition.ipynb 仅在本地
├── notes/                分析决策、阶段报告、任务 12 报告和答辩摘要的 Markdown 原稿
├── output/pdf/           12_integrated_report.pdf 和 12_defense_summary.pdf
├── results/figures/      各阶段图件，含任务 12 的五幅汇总图
├── results/tables/       汇总结果与 12_broad_effects.csv
├── scripts/              分析、核验和报告生成脚本
├── data/                 raw、interim 和 processed，原始矩阵与 H5AD 留在本地
├── environment.yml       主分析环境的直接依赖
└── environment.lock.yml  主分析环境的 Linux 版本记录
```

## 🔁 复现

### 任务 12 复核

报告第 3–4 页分别展示全图谱和 T/NK 子集的配对结果，第 5–8 页讨论 CD8 状态、候选通讯与空间分布。第 9–12 页依次列出方法决策、四级结论、研究局限和复现步骤。

在 WSL2 Ubuntu 24.04 的仓库根目录运行以下命令。以下命令假定主环境安装在 `/root/micromamba/envs/fushiproj`，其他安装位置请替换解释器路径。核验脚本只用 Python 标准库，请保持断言开启。

**公开汇总复核**可在新克隆的仓库中运行，无需原始矩阵、H5AD 或任务 7 的配对表。

```bash
/root/micromamba/envs/fushiproj/bin/python scripts/validate_integrated_report.py --public
```

[核验脚本](scripts/validate_integrated_report.py)会打印质控数量、注释一致率的两个分母、16 大类中的 7 项稳健结果，以及 T/NK、CD8、通讯和空间检查结果。两套空间模型的 B 谱系最大连通区应分别有 141 和 142 个点，其中 137 个重合。公开模式不从患者计数重建配对差。

**本地完整复算**还需要 `results/tables/` 中的 `07_samples.csv`、`07_patient_pairs.csv`、`07_sample_proportions.csv`、`07_paired.csv`、`07_sensitivity.csv` 和 `08_sample_composition.csv`。任务 7 的配对明细保留在本地。

```bash
/root/micromamba/envs/fushiproj/bin/python scripts/validate_integrated_report.py
```

完整模式从样本计数复算 16 个大类、23 个常规簇和 12 个 T/NK 亚簇，共 51 项配对效应，分别核对三组 BH 校正后的 q 值。

**可选重建**会先核验公开汇总，再覆盖两份 PDF 和 `results/figures/12_*.png` 中的五幅图。阅读报告或运行上述两种数值复核时可以跳过这一步。

```bash
/root/micromamba/envs/fushiproj/bin/python scripts/build_integrated_report.py --public
```

[制图脚本](scripts/build_integrated_report.py)另需 Pillow、ReportLab、Poppler 的 `pdftoppm`，以及微软雅黑常规和粗体字体 `msyh.ttc`、`msyhbd.ttc`。主环境锁文件未包含全部制图依赖。WSL 默认从 `/mnt/c/Windows/Fonts` 读取字体，可用 `--fonts` 指定字体目录，用 `--poppler` 指定 `pdftoppm` 的可执行文件路径。

### 上游分析环境

任务 10 和 11 使用独立环境，详见[通讯分析](notes/10_communication.md)和[空间分析](notes/11_spatial.md)。下列命令用于创建主分析环境。

```bash
# 1. 按锁定版本创建环境（Linux / WSL2）
micromamba create -f environment.lock.yml


# 2. 验证环境
/root/micromamba/envs/fushiproj/bin/python scripts/check_env.py

# 3. 按任务顺序运行 notebooks（原始数据需自行从 GEO / 10x 下载）
/root/micromamba/envs/fushiproj/bin/python -m jupyter lab notebooks/
```

- 原始数据与大型中间文件（.h5ad）不提交到 Git，可从公开数据源重新获取；仓库保存代码、决策记录与可分享的结果
- AnnData 对象结构：`X` 表达矩阵、`obs` 细胞元数据与注释、`var` 基因信息、`obsm` PCA/UMAP/空间坐标、`uns` 分析设置与汇总
- 锁版本的原因：记录分析运行时实际使用的软件组合，减少升级造成的不可复现差异

## 📚 数据来源

- 单细胞免疫组成来自肺腺癌 [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907) 和 [GSE154826](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154826)，另以结直肠癌 [GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465) 对照。
- 组织层复核使用 [TCGA-LUAD](notes/17_tcga_bridge.md) 和 CPTAC 肺腺癌队列。空间定位对照肺鳞癌与肺腺癌各一张切片，交互图保留[原肺鳞癌切片](notes/11_spatial.md)。
- 治疗前应答分析使用 [GSE126044](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126044) 和 [GSE161537](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161537)，基因覆盖和应答定义不同，分别报告。

## ⚠️ 局限性与证据边界

- 两批肺腺癌单细胞的相对组成方向一致。组织 RNA 和蛋白替代分数混合了细胞组成与表达状态，无法估计单位面积细胞密度或杀伤能力。
- 细胞通讯的池内富集、患者配对差异和真实信号传递是三个问题。巨噬来源 IL-10 经 Treg 影响 NK 的路径仍为假说。
- 各病理仅一张切片。B 谱系富集区需要独立病理证据才能判断是否为成熟 TLS。CD8 拟时序只刻画状态排序，稀有 ILC 样群的身份仍待核实。
- 结直肠癌的方向差异限制了跨癌种外推。下一步可在独立队列检验注释和表征的泛化，并对照配对组织的细胞密度和蛋白定位。

## 📖 引用

```bibtex
@misc{pubkk_lung_immune_atlas_2026,
  author = {pub.kk},
  title  = {肺腺癌单细胞与空间转录组肿瘤微环境图谱},
  year   = {2026},
  url    = {https://github.com/2427272221/lung-immune-atlas},
  note   = {Reanalysis of public single-cell, spatial and bulk data including GSE131907}
}
```

---

<div align="center">

作者 [pub.kk](https://github.com/2427272221) · 问题与讨论欢迎提 [Issue](https://github.com/2427272221/lung-immune-atlas/issues)

**结论的强度不超过证据的强度。**

</div>
