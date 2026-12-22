# 数据与参数决策记录

## 任务 0：运行平台与项目范围

- 项目代码目录使用 D:\fushiproj，在 Ubuntu WSL2 中通过 /mnt/d/fushiproj 访问。
- 运行环境使用 WSL2 Linux，避免在原生 Windows 上处理 Squidpy 依赖。
- 先用 Python 3.12 和 Conda channels（conda-forge、bioconda）创建环境，随后导出 environment.lock.yml 记录实际解析版本。
- 当前 WSL2 没有 Conda 或 Mamba，因此安装 Micromamba 2.10.0 到 WSL 用户目录。Python 3.12 环境实测解析为 Scanpy 1.12.5、Squidpy 1.8.2、AnnData 0.13.5，完整包清单保存在 environment.lock.yml。
- WSL 默认 DNS 无法解析下载站点；本次安装通过现有 Windows 代理的 WSL 网关临时访问网络，没有把代理地址写入项目配置。
- 环境冒烟测试成功，Scanpy PBMC 3k 数据形状为 2700 × 32738。环境脚本使用包元数据读取版本号，避免访问已弃用的 __version__ 属性。
- 邻近目录 tcga-luad-project/ 是既有 bulk TCGA 分析，本仓库不改动或纳入该目录。
- 数据集计划为 GSE131907 肺腺癌肿瘤与正常肺子集，以及 10x Genomics Human Lung Cancer (FFPE) Visium 单切片。具体样本纳入标准留待任务 1 核对元数据后记录。
- 原始数据和大型中间矩阵留在 Git 之外。若 /mnt/d 上的大矩阵读写成为瓶颈，再把数据临时复制到 WSL 文件系统，并记录迁移理由。
