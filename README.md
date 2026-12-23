# 肺腺癌单细胞与空间转录组肿瘤微环境图谱

本项目使用公开肺癌数据，构建可复现的单细胞与空间转录组肿瘤微环境图谱。GSE131907 已完成质量控制、标准化、高变基因筛选、PCA、Harmony 对比和 Leiden 聚类。细胞类型注释以分辨率 0.8 的 26 个簇为单位。

## 数据计划

- **单细胞转录组**：GEO 数据集 GSE131907。首轮计划选取肺腺癌肿瘤与正常肺样本，控制计算规模，并在 notes/decisions.md 记录纳入标准和选择理由。作者提供的细胞注释将作为参考标签。
- **空间转录组**：10x Genomics 官方 Human Lung Cancer (FFPE) Visium 数据。先以单张切片验证读取、空间坐标和可视化流程。

下载前会核对样本元数据、文件格式和数据使用说明。原始数据及大型中间文件不提交到 Git。

## 分析计划

1. **已完成** GSE131907 样本元数据探查，确定肿瘤和正常肺主线子集。
2. 主线从 100,217 个细胞保留 96,699 个。QC 对象位于 `data/processed/adata_qc.h5ad`，标准化对象位于 `data/processed/adata_norm.h5ad`，这些大文件不进入 Git。归一化使用每细胞总量 10,000 后 log1p。Seurat v3 基于原始 counts 层标记 3,000 个高变基因，矩阵保留全部 29,634 个基因。仅用高变基因做 PCA，保留未校正和按样本校正的两张邻居图供比较。
3. 分析重点细胞群的状态和拟时序，并评估细胞间配体—受体通讯。
4. 处理 Visium 切片，检查空间表达和组织坐标，展示主要免疫细胞的空间分布。
5. 整理图表、参数和局限性，说明单细胞与空间数据之间可以支持的结论。

## 仓库结构

fushiproj/
├── data/                 原始和中间数据，默认不进 Git
├── notebooks/            按任务编号保存的探索记录
├── notes/                数据和参数决策记录
├── results/figures/      图件
├── results/tables/       汇总表
├── scripts/              验证脚本和稳定后的代码
├── environment.yml       直接依赖
└── environment.lock.yml  环境创建后导出的完整版本记录

## 任务 0：环境

代码和项目文件放在 D:\fushiproj，WSL2 Ubuntu 中对应 /mnt/d/fushiproj。在 WSL 终端进入项目目录后运行命令。

当前 WSL2 中已安装 Micromamba 2.10.0。已有环境在交互式 Bash 中使用 `micromamba activate fushiproj`。如果当前 root 会话没有加载 shell hook，可在该会话运行以下命令。

```bash
cd /mnt/d/fushiproj
export MAMBA_ROOT_PREFIX=/root/micromamba
eval "$(/root/.local/bin/micromamba shell hook --shell bash)"
micromamba activate fushiproj
python -c 'import sys; print(sys.executable)'
```

在新机器上，可用 `micromamba create -f environment.lock.yml` 按已记录的版本创建 Linux 环境，也可用 `environment.yml` 重新解析依赖。创建完成后可用 `micromamba run -n fushiproj python scripts/check_env.py` 运行验证脚本。

验证通过后，运行 **micromamba env export --name fushiproj > environment.lock.yml** 保存实际解析出的完整包版本和构建号。该锁文件记录当前 WSL2 的 Linux-64 环境。

Seurat v3 高变基因计算依赖 `scikit-misc`，直接依赖已列入 `environment.yml`，具体解析版本和构建号同步记录在 `environment.lock.yml`。

任务 0 验证结果：Scanpy 1.12.5、Squidpy 1.8.2、AnnData 0.13.5；PBMC 3k 的 AnnData 形状为 2700 × 32738。

数据初期可以放在 /mnt/d/fushiproj/data。当大矩阵读写速度明显受限时，再把原始数据和中间 .h5ad 文件临时放到 WSL Linux 文件系统，并在决策记录里写明位置与原因。

## 任务 4　PCA 与批次校正对比

在已激活的环境中，从仓库根目录运行 `jupyter lab notebooks/04_pca_batch.ipynb`。按顺序执行 [Notebook](notebooks/04_pca_batch.ipynb) 会调用 `scripts/` 下的计算和绘图代码。输入需有任务 3 的标准化对象。默认复用本地检查点，可用 `FORCE_RECOMPUTE=True` 全量重算。

对照 [100 个 PC 的肘部图](results/figures/04a_pca_elbow.png)、[PC1–5 载荷表](results/tables/04a_pca_loadings_top20.csv)、[样本与来源](results/figures/04b_umap_comparison_pc030.png)、[作者细胞大类](results/figures/04b_umap_cell_types_pc030.png) 及 [分组诊断表](results/tables/04b_batch_diagnostics_pc030.csv) 后，确定 `N_PCS_KEEP = 30` 和 `USE_HARMONY = True`。任务 4 的本地对象 `data/processed/adata_pca_batch_pc030.h5ad` 保留两套坐标和邻居图。选用 Harmony 的理由及 T/NK 边界变化见[决策记录](notes/decisions.md)。

## 任务 5　Leiden 聚类

在 WSL 环境中从 [Notebook](notebooks/05_clustering.ipynb) 顺序运行三档对比。以 Harmony 校正后的 30 个 PC、15 个邻居和随机种子 0 建图，在同一张图上分别运行分辨率 0.4、0.8、1.2。先检查簇大小、样本组成和全基因表达候选标记，聚类与表达筛查固定后才读取作者注释。事后计算的纯度作为人工选档的辅助信息。

对照[三档 UMAP](results/figures/05_leiden_umap.png)、[逐簇诊断](results/figures/05_cluster_diagnostics.png)与[汇总表](results/tables/05_resolution_summary.csv)后，选定 `SELECTED_RESOLUTION = 0.8`。主列 `obs['leiden']` 与 `obs['leiden_08']` 一致。完整的 96,699 个细胞、29,634 个基因、原始计数、三档标签、Harmony 邻居图及两套坐标均保留在本地 `data/processed/adata_clustered.h5ad`。23、24、25 簇留待单独复核，详见[决策记录](notes/decisions.md)。

## 任务 6　人工注释与作者对照

在 [06_annotation.ipynb](notebooks/06_annotation.ipynb) 中，从聚类对象读取标准化 X，逐簇做全基因 Wilcoxon 检验。已有相同输入和全基因检验缓存时核对指纹后复用，否则全量重算。[标记复核表](results/tables/06_markers_review.md)和[初版映射](results/tables/06_initial_cluster_annotations.csv)先保存，再读取作者注释。[修订后的人工注释](results/tables/06_cluster_annotations.csv)将簇 3 记为 NK/细胞毒 T 混合簇。本地对象为 `data/processed/adata_annotated.h5ad`。

[逐簇一致率报告](notes/06_agreement.md) · [标记点图](results/figures/06_marker_dotplot.png) · [注释 UMAP](results/figures/06_annotation_umap.png) · [混淆矩阵](results/tables/06_confusion_matrix.csv)

## AnnData 数据结构

- **X**：细胞 × 基因的表达矩阵。
- **obs**：每个细胞对应的样本、质控指标和注释等信息。
- **var**：每个基因对应的名称、筛选状态和注释等信息。
- **obsm**：与细胞逐一对应的多维数据，例如 PCA、UMAP 坐标或空间坐标。
- **uns**：不与单个细胞或基因逐行对应的分析设置、颜色和汇总信息。

## 为什么锁版本和忽略原始数据

锁定实际依赖版本能记录分析运行时使用的软件组合，减少软件升级造成的差异。原始测序数据和大型矩阵通常体积很大，也能从公开数据源重新获取，因此仓库保存分析代码、决策记录和可分享的结果，不保存原始数据。
