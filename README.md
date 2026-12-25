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
| 注释 | 26 簇 → 16 大类 | 与作者标签一致率 94.49%（主口径）/ 96.22%（清晰谱系口径） |
| 组成分析 | **7 项稳健变化** | 预先声明标准：主分析 q < 0.05 且三套敏感性分析方向一致 |
| T/NK 亚群 | 13 簇 · 10/10 患者同向 | 两支 NK 与细胞毒 T 下降、Treg 上升（淋巴细胞内部构成） |
| 空间分析 | 3,858 spot · 142-spot 聚集区 | B 谱系最大聚集区，100 个 spot 检出 CD79A，作 TLS 候选区域 |

<div align="center">

<img src="results/figures/06_annotation_umap.png" width="72%" alt="Annotation UMAP" />

*16 大类注释 UMAP（任务 6）。逐簇证据见 [标记复核表](results/tables/06_markers_review.md) 与 [一致率报告](notes/06_agreement.md)。*

</div>

## 🔍 核心发现

- **组成偏移（7 项稳健）**：肿瘤上皮、B 谱系（B/浆细胞合并）、Treg 相对占比升高；AT1、NK/细胞毒 T 混合簇、巨噬细胞、炎症单核细胞相对占比降低。所有「降低」均为相对构成降低，不宣称绝对数量减少；炎症单核方向与预设相反，如实披露。
- **混合簇拆分**：原 NK/细胞毒 T 混合簇在亚聚类中被干净拆开——76.10% 进入两个 NK 簇、11.15% 为细胞毒 T（含 γδ 成分）、12.75% 为其他/混合。淋巴细胞内部两支 NK 与细胞毒 T 均下降、Treg 上升，**10/10 位患者同向**；另发现带耗竭倾向的 Trm 样 CD8 升高，及一个 ILC 样稀有群候选。
- **拟时序（阴性结果）**：数据不支持单一的「效应 → 耗竭」轨迹，该轴更像细胞毒成熟梯度，耗竭标记不一致。拟时序是相对状态排序，不是真实时间或谱系证据。
- **细胞通讯**：LIANA（无置换检验，不报通讯 q 值）检出巨噬 → Treg 的 IL10、巨噬 → CD8 的 CXCL9/10–CXCR3 与 CD274–PDCD1、巨噬 → 内皮的 VEGF 等**潜在互作表达证据**；TGFB 与 CCL5–CCR5 未过表达门槛，同样报告。
- **空间定位**：B 谱系聚集区是空间层最扎实的发现（双模型 141/142 spot、重合 137）。Treg–肿瘤上皮邻域相关在控制测序深度后降至 −0.005，**不支持**空间邻近结论；NK 混合簇校正相关 0.233 但留出标记不一致，降级为探索性。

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
| 7 | 患者配对组成统计（CLR + BH，7 项稳健） | [决策记录](notes/decisions.md) |
| 8 | T/NK 亚聚类（13 簇，混合簇拆分） | [08_tnk_subcluster.ipynb](notebooks/08_tnk_subcluster.ipynb) · [定版报告](notes/08_annotation_review.md) |
| 9 | CD8 拟时序（阴性结果） | [09_cd8_pseudotime.ipynb](notebooks/09_cd8_pseudotime.ipynb) · [报告](notes/09_cd8_trajectory.md) |
| 10 | LIANA 细胞通讯（潜在互作证据） | [10_communication.ipynb](notebooks/10_communication.ipynb) · [报告](notes/10_communication.md) |
| 11 | Visium 空间解卷积与邻域分析 | [11_spatial_deconv.ipynb](notebooks/11_spatial_deconv.ipynb) · [报告](notes/11_spatial.md) |
| 12 | 整合报告（进行中） | — |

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
- **标准预先声明**：稳健性门槛在看结果之前定好，三套敏感性分析方向一致才进结论
- **参数留决策记录**：PC 数、聚类分辨率按粒度与跨档稳定性论证，不按「哪个 q 值最好看」选，见 [notes/decisions.md](notes/decisions.md)
- **阴性结果进报告**：拟时序、TGFB 通讯、Treg 空间邻近三处阴性均完整保留与讨论
- **独立复算脚本**：`scripts/validate_tnk_outputs.py`、`scripts/validate_cd8_pseudotime.py` 等可独立核对标签、分母与校正

## 📁 仓库结构

```text
fushiproj/
├── notebooks/            按任务编号的分析记录（01–11）
├── notes/                参数决策记录与各阶段定版报告
├── results/figures/      图件
├── results/tables/       汇总表（结论数字可逐项回查）
├── scripts/              计算、绘图与独立验证脚本
├── data/                 原始与中间数据（大文件不进 Git）
├── environment.yml       直接依赖
└── environment.lock.yml  完整版本锁定记录
```

## 🔁 复现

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

- [ ] 整合报告与答辩摘要定版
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
