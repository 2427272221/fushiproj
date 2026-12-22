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

## 任务 1：GSE131907 数据探查与首轮子集

- 作者注释表统计为 208,506 个细胞、58 个样本，含 tLung、tL/B、nLung、nLN、mLN、mBrain、PE 七种来源。
- 首轮主线纳入 tLung、tL/B、nLung，合计 26 个样本、100,217 个细胞。肿瘤组 tLung + tL/B 为 15 个样本、57,222 个细胞，正常肺组 nLung 为 11 个样本、42,995 个细胞。GEO 说明 tL/B 是晚期 LUAD 肺肿瘤组织样本，经 EBUS 或支气管镜获取，因此纳入肿瘤组。选择这一范围是为了集中比较肿瘤与正常肺微环境，同时把样本规模控制在首轮可管理范围。nLN、mLN、mBrain 和 PE 暂留作扩展。由于 tL/B 的疾病阶段和取材方式可能与手术切除的 tLung 不同，后续将用仅含 tLung 的分析做敏感性对照，检查合并肿瘤组的主要结论是否受 tL/B 影响。
- 单样本细胞数为 1,070–5,798，中位数 3,488。NS_06 数量最低，LUNG_N20 最高；1.5×IQR 描述界限未标记任何样本为异常值。
- 当前注释文件和原始计数矩阵均已完整检查。矩阵为 29,634 个基因 × 208,506 个细胞，细胞列名唯一，并与注释中的 208,506 个 Index 完全匹配。基因名采用 symbol 风格，Ensembl-like ID 为 0 个，符号兼容格式为 29,633 个；剩余 1 个是包含斜杠的 THRA1/BTR gene symbol。没有重复基因名，也没有字段数不匹配的矩阵行。首个基因是 A1BG，最后一个是 bP-2189O9.3。矩阵以原始 UMI 计数保存于 data/raw，未做过滤或标准化。
