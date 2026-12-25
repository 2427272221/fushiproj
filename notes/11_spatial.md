# 任务 11　Tangram 空间去卷积报告

## 结论摘要

**这张切片对上皮空间格局的支持强于对 Treg 和 NK 混合群邻近关系的支持。** Tangram clusters 的全量模型和留出验证模型均完成 1,000 轮训练。两套模型都输出 3,858 个组织内 spot × 16 类的相对映射权重。权重均非负，导出后每行之和与 1 的偏差小于 2.1×10⁻¹²。

留出基因检验是本任务的主要可信度检查。随机留出的 1,731 个基因，原始计数预测的 Spearman 中位数为 0.589，而仅用训练基因测序深度的基线为 0.587。按各自训练基因总量归一化后，预测相关中位数为 0.111。EPCAM、MARCO、FOXP3 的归一化 Spearman 分别为 0.476、0.266、0.124。随机基因结果显示，原始相关很大一部分来自 spot 测序深度，不能把原始相关直接当作细胞类型证据。

控制中心点与邻域测序深度后，Treg 与邻点肿瘤上皮权重的相关从 0.114 降到 −0.005，NK/细胞毒 T 混合群从 0.448 降到 0.233。混合群的留出标记 GNLY 和 KLRD1 方向不一致。该切片不能为任务 10 的配体–受体互作提供一致的空间证据。

**B 谱系聚集区值得优先复核。** 两套模型最大连通区共有 137 个 spot。验证模型中最大连通区有 142 个 spot，其中 100 个检出 CD79A，17 个检出 MS4A1。该区域可作为三级淋巴结构（TLS）的病理复核候选，尚不能据此认定 TLS。

## 数据与方法

- 10x Human Lung Cancer FFPE D1 切片是肺鳞癌。矩阵和 metrics_summary.csv 的 UMI 中位数为 13,633，网页摘要写 13,991。报告采用可复算的矩阵和 CSV 数值，并保留差异。
- 3,858 个组织内 spot 来自 4,992 个阵列位置。参考为 GSE131907 肺腺癌注释对象，纳入 96,595 个细胞、26 份样本和 16 个任务 7 大类。NK 类保留 NK/细胞毒 T 混合标签。
- 空间重复符号按原始计数相加。18,063 个空间检出符号中，16,734 个与参考匹配（92.64%），覆盖 70,514,850 个空间 UMI（97.05%）。根据参考表达过滤后，11,570 个建模基因覆盖 65,058,147 个空间 UMI（89.54%）。两项覆盖率均以原始空间总 UMI 为分母。详见[基因交集及过滤标记](../results/tables/11_gene_intersection.csv.gz)。
- 参考先按大类求原始计数总和，并核对总计数与 96,595 个细胞的分组均值完全闭合。Tangram 使用 mode=clusters、scale=True、RNA-count density prior、lambda_d=1、lambda_g1=1、lambda_g2=lambda_r=0、学习率 0.1、种子 11、CPU 四线程。
- 原始映射矩阵给出每类在 spot 间的分布。先乘以各类在参考中的细胞占比，再按 spot 归一化，得到[全量相对权重](../results/tables/11_weights_full.csv.gz)和[验证相对权重](../results/tables/11_weights_validation.csv.gz)。权重受参考组成影响，不能与任务 7 的样本比例直接作差。

## 训练、复算与留出

[cell2location 预检](11_spatial_preflight.md)跑通两阶段，峰值内存 1.09 GiB。按试跑的小批量配置外推，参考阶段约需 25.00 小时，空间阶段约需 245.57 小时。两者均超过 2 小时预算。整批训练的实际时间和全量峰值内存未知。经确认改用独立环境中的 Tangram 1.0.4，保留全部 16 类。

同一全尺寸输入各短测 10 轮。[原版](../results/tables/11_tangram_pilot.json)预热后每轮中位耗时 6.74 秒，外推 1,000 轮需 112.3 分钟，峰值内存 2.28 GiB。利用 16 类聚合矩阵重排余弦计算后，[核对版](../results/tables/11_tangram_audit.json)每轮中位耗时 0.122 秒，外推约 2.03 分钟，含梯度核对的进程峰值为 2.45 GiB。外推只计训练迭代，下表为实际映射耗时。

| 模型 | 建模基因 | 轮数 | 用时 | 峰值内存 | 末 50 轮损失变化 |
|---|---:|---:|---:|---:|---:|
| 全量 | 11,570 | 1,000 | 118.5 秒 | 1.49 GiB | 7.8×10⁻⁶ |
| 验证 | 9,809 | 1,000 | 132.1 秒 | 1.35 GiB | 8.1×10⁻⁶ |

第 1 和第 10 轮在相同参数上核对两种实现，损失差小于 1.2×10⁻⁷，梯度最大绝对差小于 2×10⁻⁹。正式训练采用 Adam，只重排乘法顺序，保留原目标项。[训练曲线](../results/figures/11_convergence.png)末段趋平。用导出映射直接重算原目标，两次结果与最后一次更新前日志的差均小于 2.1×10⁻⁷，见[复算记录](../results/tables/11_fit_checks.json)。

预先指定的标记中有 30 个进入建模集。另从其余基因中无放回随机留出 15%（1,731 个），共留出 1,761 个，占建模集的 15.22%。[验证划分](../results/tables/11_gene_split.csv.gz)中仅 9,809 个训练基因参与优化及空间密度先验计算。用验证映射乘以各参考类别的留出基因总计数得到预测表达。实测和预测分别除以各自的训练基因总量并乘以一万。验证检验同一张切片上未参与拟合的基因，不能衡量跨患者泛化。

### 随机留出基因的预测能力

每个基因跨 3,858 个 spot 计算相关，表中为 1,731 个随机基因的中位数和四分位区间。指定标记另报。

| 比较 | Spearman ρ [Q1, Q3] | Pearson r [Q1, Q3] |
|---|---:|---:|
| 预测计数与实测计数 | 0.589 [0.322, 0.744] | 0.607 [0.358, 0.749] |
| 仅用实测训练深度与实测计数比较 | 0.587 [0.286, 0.746] | 0.593 [0.274, 0.748] |
| 各自按训练深度归一化后 | 0.111 [0.023, 0.216] | 0.055 [0.011, 0.126] |

逐基因比较，原始 Spearman 超过深度基线的有 991/1,731 个，差值中位数仅 0.0011。检出率低于 10% 的 219 个基因归一化后中位 ρ 为 0.026，其余 1,512 个为 0.127。详见[验证分布图](../results/figures/11_heldout_validation.png)、[汇总表](../results/tables/11_heldout_summary.csv)和[逐基因结果](../results/tables/11_heldout_genes.csv.gz)。

### 留出标记与 H&E 对照

| 留出标记 | 检出 spot | 归一化预测与实测 ρ | 对应类别权重与归一化实测 ρ |
|---|---:|---:|---:|
| EPCAM | 2,807 | 0.476 | 0.577 |
| KRT19 | 3,121 | 0.592 | 0.584 |
| SFTPC | 889 | 0.393 | 0.418 |
| AGER | 2,656 | 0.174 | 0.080 |
| MARCO | 1,335 | 0.266 | 0.260 |
| FOXP3 | 339 | 0.124 | 0.133 |
| GNLY | 979 | −0.040 | −0.027 |
| KLRD1 | 1,130 | 0.089 | 0.066 |
| CD79A | 550 | 0.298 | 0.307 |
| MS4A1 | 204 | 0.009 | 0.012 |

[全部 30 个标记](../results/tables/11_heldout_markers.csv)中，EPCAM、KRT19 对上皮信号的支持较一致。AT2 的 SFTPC 对应较好，AT1 的 AGER 与权重相关较弱。FOXP3 检出稀疏，Treg 权重的解释需谨慎。两次拟合的[逐类权重相关](../results/tables/11_type_stability.csv)为 0.865–0.996，两次使用相同切片和大部分相同基因，不能据此确认类别身份。

[16 类权重图](../results/figures/11_weights_he.png)按各类第 99 百分位分别封顶。可在同一类内看位置，跨类比较需查权重表。[H&E 与留出实测对照](../results/figures/11_he_validation.png)同时显示测序深度。全量模型肿瘤上皮权重前 10% 的 spot 比其余位置灰度略低（中位 164.8 对 169.7），验证训练基因 UMI 明显较高（21,077 对 9,353），见[图像对照表](../results/tables/11_he_comparison.csv)。切片没有病理分区，不能用灰度或参考标签确认肿瘤边界、间质分区和残存肺泡。

## 空间结果

组织内六邻接图有 3,858 个节点、11,243 条边，没有孤立节点。共定位矩阵分别以原始相对权重和 spot 内 CLR 权重计算。同点矩阵为对称相关，邻域矩阵按中心点读取邻点平均权重。图中使用官方像素坐标，未划定病理边界。

### Treg 和 NK 混合群与肿瘤上皮

下表在全量模型的**全部 3,858 个 spot**上计算 Spearman 相关。每个中心点只取组织内实际存在的相邻点，排除自身。校正时，对中心类别和邻域上皮权重的秩分别回归中心及邻域平均测序深度的秩，再计算残差相关。两套模型均以验证集的 9,809 个训练基因总量定义深度。

| 中心类别 | 肿瘤上皮同点相关 | 肿瘤上皮邻域相关 | 控制中心及邻域深度后 |
|---|---:|---:|---:|
| Treg | 0.103 | 0.114 | -0.005 |
| NK/细胞毒 T 混合 | 0.468 | 0.448 | 0.233 |

中心化对数比（CLR）变换后，Treg 的邻域相关为 0.006，验证模型为 −0.015。NK 混合群分别为 0.340 和 0.335。实测 FOXP3、IL2RA 与邻域 EPCAM 的相关分别为 −0.028 和 0.023，GNLY 和 KLRD1 分别为 −0.044 和 0.121。可对照[共定位热图](../results/figures/11_colocation.png)、[同点矩阵](../results/tables/11_colocation_weights_same.csv)、[邻域矩阵](../results/tables/11_colocation_weights_neighbor.csv)、[深度敏感性](../results/tables/11_depth_sensitivity.csv)及[实测标记](../results/tables/11_measured_proximity.csv)。

另按各类相对权重取前 10%（每类 386 个 spot）检查距离。Treg 和 NK 混合群分别有 5 个和 34 个高权重点与上皮高权重点重合。计入重合点，一个阵列中心间距内分别有 93 个和 186 个。见[距离与阈值敏感性](../results/tables/11_focus_proximity.csv)。距离和相关描述不同的空间特征，均不能证明细胞接触。

### B 谱系聚集区

全量与验证模型的前 10% 高权重点中，最大连通区各有 141 和 142 个 spot，交集 137 个，并集 146 个（Jaccard 0.938）。验证模型有 531 条高权重点之间的边，相同数量的点在组织内均匀随机分布时期望为 112.3 条。这只是描述性参照，未控制组织结构和局部空间自相关。阈值改为前 5% 或前 15% 后，验证模型最大区域为 50 或 178 个点，边界随阈值而变。

在未使用 CD79A、MS4A1 训练的验证模型中，最大区域内外的 CD79A 检出率分别为 70.4% 和 12.1%，MS4A1 为 12.0% 和 5.0%。两种标记支持程度不同。可据[聚集区与局部 H&E 图](../results/figures/11_focus_regions.png)、[区域成员](../results/tables/11_b_membership_validation.csv)、[标记检出](../results/tables/11_b_regions_validation.csv)及[阈值汇总](../results/tables/11_b_summary.csv)定位复核。单切片的聚集格局不能复现任务 7 的配对比例变化，亦不能确认 TLS。

## 复现方法

**只复核结果**时，在项目根目录或 notebooks 目录执行[任务 11 Notebook](../notebooks/11_spatial_deconv.ipynb)。前 8 个单元保留 cell2location 预检。后续单元从已提交的表格复算划分、闭合、分位数、六邻接和共定位矩阵，无需原始数据或重新训练。预检绘图单元会重新生成 CPU 短测图。

**从原始数据重跑**时，在 WSL2 Ubuntu-24.04 的项目副本中操作，避免覆盖原有结果。准备 `data/processed/adata_annotated.h5ad`，并将[10x 肺鳞癌 FFPE 数据](https://www.10xgenomics.com/datasets/human-lung-cancer-ffpe-2-standard)的过滤矩阵、空间压缩包、网页摘要、指标表依次放入 `data/raw/11_visium/`，文件名和校验值见[预检 JSON](../results/tables/11_preflight.json)。将空间压缩包解到该目录并保留 `spatial/`。制图需要微软雅黑或 Noto Sans CJK。

以下命令从项目根目录执行。独立虚拟环境可读取基础环境的依赖，新增软件安装在子环境中。仅复现 Tangram 时可跳过 cell2location 环境安装与短测。

```bash
export FUSHIPROJ_BASE="${FUSHIPROJ_BASE:-$HOME/micromamba/envs/fushiproj}"
"$FUSHIPROJ_BASE/bin/python" scripts/spatial_setup_env.py tangram
"$FUSHIPROJ_BASE/bin/python" scripts/spatial_setup_env.py cell2location
bash scripts/spatial_run_wsl.sh tangram scripts/spatial_preflight.py
bash scripts/spatial_run_wsl.sh scripts/spatial_benchmark.py

# 原版短测写入基因划分，随后核对目标和梯度，再执行两套映射。
bash scripts/spatial_run_wsl.sh tangram scripts/spatial_tangram.py pilot --epochs 10
bash scripts/spatial_run_wsl.sh tangram scripts/spatial_tangram.py audit --epochs 10
bash scripts/spatial_run_wsl.sh tangram scripts/spatial_tangram.py full --epochs 1000
bash scripts/spatial_run_wsl.sh tangram scripts/spatial_tangram.py validation --epochs 1000
bash scripts/spatial_run_wsl.sh tangram scripts/spatial_validation.py
bash scripts/spatial_run_wsl.sh tangram scripts/spatial_neighbors.py
bash scripts/spatial_run_wsl.sh tangram scripts/spatial_figures.py
```

## 限制

这是一张肺鳞癌 FFPE 切片，参考为不同患者的肺腺癌单细胞图谱。FFPE 探针捕获与新鲜组织单细胞测序在 RNA 质量、覆盖和捕获机制上存在差异。面板缺少 CD8B、KRT18 和 SFTPA2，限制 CD8 与上皮亚型的分辨。NK 类保留 NK/细胞毒 T 混合标签。相对映射权重只适合探索大类分布，不具有单细胞分辨率，不能给出绝对丰度、细胞接触或真实信号传递。跨病理类型的外推仍需更多切片、病理标注和独立实验验证。
