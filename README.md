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

**[整合报告 PDF · 12 页](output/pdf/12_integrated_report.pdf)** · **[答辩摘要 PDF · 1 页](output/pdf/12_defense_summary.pdf)** · [报告原文](notes/12_integrated_report.md) · [摘要原文](notes/12_defense_summary.md) · [16 类效应表](results/tables/12_broad_effects.csv)

[研究问题](#-研究问题) · [关键数字](#-关键数字) · [核心发现](#-核心发现) · [分析链路](#-分析链路) · [任务索引](#-任务索引) · [复现](#-复现) · [局限性](#️-局限性与证据边界)

</div>

---

## ❓ 研究问题

> **肿瘤组织相对配对正常组织，免疫构成发生了什么可信的偏移？**

基于公开数据 **GSE131907**（肺腺癌单细胞转录组）与 **10x Visium** 肺癌切片，构建从质控、整合、聚类注释，到组成统计、亚群分析、拟时序、细胞通讯与空间定位的完整分析链路。本项目的统计立场：**患者是样本量，细胞不是**——所有组成结论在患者层面做配对检验，弱信号降级，阴性结果如实报告。

## 📊 关键数字

| 指标 | 结果 | 说明 |
|---|---|---|
| 样本 | 26 个样本 · 16 位患者 | 10 对肿瘤–正常配对，统计以患者为单位 |
| 细胞 | **96,699 / 100,217** | 质控后保留；3,000 个 seurat_v3 高变基因，30 PC + Harmony |
| 注释 | 26 簇中有 23 个常规簇归入 16 大类 | 初版注释与作者标签一致率为 91,273/96,595（94.49%），再排除增殖簇后为 91,273/94,863（96.22%） |
| 组成分析 | **16 类中 7 类达到稳健判据** | 10 对手术样本共 77,858 个细胞。配对 CLR 检验 BH q < 0.05，且与含活检、仅手术两套敏感性比较同向 |
| T/NK 亚群 | 13 簇中纳入 12 簇 | 只排除亚簇 12 的 7 个细胞。全队列纳入 39,854 个 T/NK 细胞，配对样本纳入 33,592 个，比例按各样本的 T/NK 子集计算 |
| 空间分析 | 3,858 spot · 142-spot 聚集区 | B 谱系最大聚集区，100 个 spot 检出 CD79A，作 TLS 候选区域 |

<div align="center">

<img src="results/figures/06_annotation_umap.png" width="72%" alt="Annotation UMAP" />

*任务 6 的 26 簇注释 UMAP 保留 3 个待复核小簇。逐簇证据见[标记复核表](results/tables/06_markers_review.md)与[一致率报告](notes/06_agreement.md)。*

</div>

## 🔍 核心发现

- **配对组成**　在 16 个大类中，肿瘤上皮（工作注释）、B 谱系和 Treg 的相对占比升高，AT1、NK/细胞毒 T 混合簇、巨噬细胞和炎症单核细胞的相对占比降低。炎症单核细胞的方向与预设相反。各类的配对差、区间与 q 值见[效应表](results/tables/12_broad_effects.csv)。
- **混合簇拆分**　原簇 3 的细胞中，76.10% 进入两支 NK，11.15% 进入细胞毒 T。以 T/NK 子集为参照，两支 NK 和细胞毒 T 的 CLR 在 **10/10 对**中下降，Treg 在 **10/10 对**中上升。Trm 样 CD8 在 9/10 对中上升，稀有的先天淋巴细胞样群仍待确认。
- **拟时序（阴性结果）**：数据不支持单一的「效应 → 耗竭」轨迹，该轴更像细胞毒成熟梯度，耗竭标记不一致。拟时序是相对状态排序，不是真实时间或谱系证据。
- **细胞通讯**　巨噬细胞到 Treg 的 IL10 表达分数在 10/10 对中升高，但 Treg 双受体亚基共检出率仅 4.14%。CXCL9/10–CXCR3、CD274–PDCD1 和 VEGFA 也有表达线索。TGFB 和 CCL5–CCR5 未过表达门槛。LIANA 未做置换检验，不能据此确认信号传递。
- **空间定位**　同一张肺鳞癌切片上，两套模型的 B 谱系最大聚集区分别含 141 和 142 个点，重合 137 个，仍需病理复核。Treg 与上皮邻域的相关在深度校正后降至 −0.005，缺乏邻近证据，也不能验证巨噬细胞与 Treg 的 IL10 互作。NK 混合群的校正相关为 0.233，留出标记方向不一致。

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
| 16 | 巨噬细胞亚群与配体来源、Harmony 校正和参数敏感性 | [任务 16 报告](notes/16_macrophage_benchmark.md) · [敏感性总图](results/figures/16c_sensitivity.png) · [核验脚本](scripts/task16_validate.py) |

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

- **患者是样本量**：组成统计在患者层面配对检验，不拿细胞数刷显著性，拒绝伪重复
- **组成数据用 CLR**：占比此消彼长，直接比比例会把「被稀释」误读为「真减少」
- **多重检验校正**：16 个大类同时检验，报 BH 校正后的 q 值而非裸 p 值
- **稳健性判据**　主分析用 10 对手术样本。含活检和仅手术的两套敏感性比较只核对方向。旧版 15 类结果已查看，16 类复算不构成独立预注册。
- **参数留决策记录**：PC 数、聚类分辨率按粒度与跨档稳定性论证，不按「哪个 q 值最好看」选，见 [notes/decisions.md](notes/decisions.md)
- **阴性结果进报告**：拟时序、TGFB 通讯、Treg 空间邻近三处阴性均完整保留与讨论
- **独立复算脚本**：`scripts/validate_tnk_outputs.py`、`scripts/validate_cd8_pseudotime.py` 等可独立核对标签、分母与校正

## 📁 仓库结构

```text
fushiproj/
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

在 WSL2 Ubuntu 24.04 的仓库根目录运行以下命令。本机项目位于 `/mnt/d/fushiproj`。已有 Micromamba 环境可直接使用 `micromamba run`。核验脚本只用 Python 标准库，请保持断言开启。

**公开汇总复核**可在新克隆的仓库中运行，无需原始矩阵、H5AD 或任务 7 的配对表。

```bash
micromamba run -n fushiproj python scripts/validate_integrated_report.py --public
```

[核验脚本](scripts/validate_integrated_report.py)会打印质控数量、注释一致率的两个分母、16 大类中的 7 项稳健结果，以及 T/NK、CD8、通讯和空间检查结果。两套空间模型的 B 谱系最大连通区应分别有 141 和 142 个点，其中 137 个重合。公开模式不从患者计数重建配对差。

**本地完整复算**还需要 `results/tables/` 中的 `07_samples.csv`、`07_patient_pairs.csv`、`07_sample_proportions.csv`、`07_paired.csv`、`07_sensitivity.csv` 和 `08_sample_composition.csv`。任务 7 的配对明细保留在本地。

```bash
micromamba run -n fushiproj python scripts/validate_integrated_report.py
```

完整模式从样本计数复算 16 个大类、23 个常规簇和 12 个 T/NK 亚簇，共 51 项配对效应，分别核对三组 BH 校正后的 q 值。

**可选重建**会先核验公开汇总，再覆盖两份 PDF 和 `results/figures/12_*.png` 中的五幅图。阅读报告或运行上述两种数值复核时可以跳过这一步。

```bash
micromamba run -n fushiproj python scripts/build_integrated_report.py --public
```

[制图脚本](scripts/build_integrated_report.py)另需 Pillow、ReportLab、Poppler 的 `pdftoppm`，以及微软雅黑常规和粗体字体 `msyh.ttc`、`msyhbd.ttc`。主环境锁文件未包含全部制图依赖。WSL 默认从 `/mnt/c/Windows/Fonts` 读取字体，可用 `--fonts` 指定字体目录，用 `--poppler` 指定 `pdftoppm` 的可执行文件路径。

### 上游分析环境

任务 10 和 11 使用独立环境，详见[通讯分析](notes/10_communication.md)和[空间分析](notes/11_spatial.md)。下列命令用于创建主分析环境。

```bash
# 1. 按锁定版本创建环境（Linux / WSL2）
micromamba create -f environment.lock.yml
micromamba activate fushiproj

# 2. 验证环境
python scripts/check_env.py

# 3. 按任务顺序运行 notebooks（原始数据需自行从 GEO / 10x 下载）
jupyter lab notebooks/
```

- 原始数据与大型中间文件（.h5ad）不提交到 Git，可从公开数据源重新获取；仓库保存代码、决策记录与可分享的结果
- AnnData 对象结构：`X` 表达矩阵、`obs` 细胞元数据与注释、`var` 基因信息、`obsm` PCA/UMAP/空间坐标、`uns` 分析设置与汇总
- 锁版本的原因：记录分析运行时实际使用的软件组合，减少升级造成的不可复现差异

## 📚 数据来源

- **单细胞**：GEO [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907)，肺腺癌肿瘤与正常肺样本；作者注释用作对照标签
- **空间**：10x Genomics Human Lung Cancer (FFPE) Visium 公开切片（肺鳞癌），单张切片验证流程

## ⚠️ 局限性与证据边界

- 空间切片为肺鳞癌、单细胞参考为肺腺癌，跨组织学类型解卷积只作探索性解读
- 组成结论是相对占比偏移，不等同于绝对细胞数量变化
- 通讯分析为配体–受体表达层面的潜在互作证据，无置换检验，不作因果宣称
- 拟时序为相对状态排序，不证明分化谱系；稀有 ILC 样群为候选发现，待独立验证
- 跨队列复现与 TCGA bulk 互证在计划中，核心结论尚未外部验证

## 🚀 后续计划

- [x] 整合报告与答辩摘要定版
- [ ] 跨队列复现三条核心结论（Treg ↑ / NK ↓ / B 谱系 ↑）
- [ ] TCGA bulk 互证：签名丰度、生存与突变负荷关联
- [ ] TLS 成熟度分级与巨噬亚群功能状态拆分
- [ ] 交互式单细胞图谱浏览器（UMAP / 基因查询 / 空间视图）

## 📖 引用

```bibtex
@misc{pubkk_fushiproj_2026,
  author = {pub.kk},
  title  = {肺腺癌单细胞与空间转录组肿瘤微环境图谱},
  year   = {2026},
  url    = {https://github.com/2427272221/fushiproj},
  note   = {Reanalysis of public data GSE131907 and 10x Visium}
}
```

---

<div align="center">

作者：[pub.kk](https://github.com/2427272221) · 问题与讨论欢迎提 [Issue](https://github.com/2427272221/fushiproj/issues)

**结论的强度不超过证据的强度。**

</div>
