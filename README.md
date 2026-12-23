# 肺腺癌单细胞与空间转录组肿瘤微环境图谱

本项目使用公开肺癌数据，构建可复现的单细胞与空间转录组肿瘤微环境分析流程。环境与仓库准备、GSE131907 数据探查、细胞质量控制以及标准化和高变基因筛选已经完成。下一阶段将继续单细胞表达分析，再处理空间转录组数据。

## 数据计划

- **单细胞转录组**：GEO 数据集 GSE131907。首轮计划选取肺腺癌肿瘤与正常肺样本，控制计算规模，并在 notes/decisions.md 记录纳入标准和选择理由。作者提供的细胞注释将作为参考标签。
- **空间转录组**：10x Genomics 官方 Human Lung Cancer (FFPE) Visium 数据。先以单张切片验证读取、空间坐标和可视化流程。

下载前会核对样本元数据、文件格式和数据使用说明。原始数据及大型中间文件不提交到 Git。

## 分析计划

1. **已完成** GSE131907 样本元数据探查，确定肿瘤和正常肺主线子集。
2. **质控、标准化和高变基因筛选已完成**。主线从 100,217 个细胞保留 96,699 个。QC 对象位于 `data/processed/adata_qc.h5ad`，标准化对象位于 `data/processed/adata_norm.h5ad`，这些大文件不进入 Git。归一化使用每细胞总量 10,000 后 log1p，Seurat v3 基于原始 counts 层标记 3,000 个高变基因，矩阵保留全部 29,634 个基因。后续进行降维、聚类和细胞类型注释。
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

当前 WSL2 中已安装 Micromamba 2.10.0。先运行 **micromamba create -f environment.yml**，按配置创建环境。创建完成后可用 **micromamba run -n fushiproj python scripts/check_env.py** 运行验证脚本。

验证通过后，运行 **micromamba env export --name fushiproj > environment.lock.yml** 保存实际解析出的完整包版本和构建号。该锁文件记录当前 WSL2 的 Linux-64 环境。

Seurat v3 高变基因计算依赖 `scikit-misc`，直接依赖已列入 `environment.yml`，具体解析版本和构建号同步记录在 `environment.lock.yml`。

任务 0 验证结果：Scanpy 1.12.5、Squidpy 1.8.2、AnnData 0.13.5；PBMC 3k 的 AnnData 形状为 2700 × 32738。

数据初期可以放在 /mnt/d/fushiproj/data。当大矩阵读写速度明显受限时，再把原始数据和中间 .h5ad 文件临时放到 WSL Linux 文件系统，并在决策记录里写明位置与原因。

## AnnData 数据结构

- **X**：细胞 × 基因的表达矩阵。
- **obs**：每个细胞对应的样本、质控指标和注释等信息。
- **var**：每个基因对应的名称、筛选状态和注释等信息。
- **obsm**：与细胞逐一对应的多维数据，例如 PCA、UMAP 坐标或空间坐标。
- **uns**：不与单个细胞或基因逐行对应的分析设置、颜色和汇总信息。

## 为什么锁版本和忽略原始数据

锁定实际依赖版本能记录分析运行时使用的软件组合，减少软件升级造成的差异。原始测序数据和大型矩阵通常体积很大，也能从公开数据源重新获取，因此仓库保存分析代码、决策记录和可分享的结果，不保存原始数据。
