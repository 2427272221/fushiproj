# 任务 8　T/NK 亚簇定版注释与配对组成

主分析采用未校正空间的 Leiden 0.8，1.0 作敏感性分析，0.6 保留作粒度对照。0.8 的 13 个簇覆盖 39,861 个细胞。簇 12 的 7 个细胞单列后，组成分析纳入 39,854 个细胞，参照为各样本中保留的 T/NK 细胞。样本共 26 份，其中 10 对手术样本进入患者内配对检验。0.8 的粒度适中，原簇 3 在三档的主要去向稳定。原始 0.6 档两个 NK 簇及 Treg 的 q 均为 0.00488，0.8 相应为 0.00635，各档的 BH 家族不同。

## 0.8 注释表

13 个簇的定版工作注释见[编号与名称映射](../results/tables/08_subcluster_annotations.csv)。候选群和样本偏倚保留在名称或说明中。检出率取簇内原始 UMI 大于零的细胞比例。任务 6 原簇标签作为来源说明。

| 簇 | 细胞数 | 样本数 | 定版工作注释 | 依据 |
|---:|---:|---:|---|---|
| 0 | 5,767 | 26 | IL7R⁺ CD4 T，初始／中央记忆样 | 5,371 个来自原 CD4 T 簇 0。IL7R 检出 78.6%，TCF7 37.2%，CCR7 31.5%，SELL 25.4%。初始与中央记忆在本簇合列。 |
| 1 | 5,197 | 26 | CD56dim NK（CD16⁺样） | FCGR3A 排第 1，KLRF1、FGFBP2、TYROBP 同列前五。全簇符合 NK 标记定义的比例为 90.71%。CD56dim 为转录组工作注释。 |
| 2 | 4,782 | 26 | S100A4⁺ 记忆样 CD4 T | 4,000 个来自原簇 0。S100A4、ANXA1、CD44 入 Top 20，CD3D 检出 82.4%，CCR7 15.4%，SELL 3.7%。 |
| 3 | 4,196 | 26 | GZMK⁺ 效应记忆样 T（CD8 为主） | GZMK 检出 80.7%，CD8A 45.6%，CD8B 34.5%，2,782 个来自原 CD8 簇 1。 |
| 4 | 4,152 | 26 | 细胞毒 T（含 γδ T 成分） | GZMH、TRGC2、NKG7、CD8B 富集。来自原簇 3 的 1,120 个细胞中，1,028 个检出 CD3D。γδ 成分按表达描述。 |
| 5 | 3,362 | 26 | Trm 样 CD8 T，伴耗竭倾向 | ZNF683、CD8A/B、ITGA1 富集。LAG3 排第 13，检出 37.4%。PDCD1、TOX 分别检出 14.8%、11.2%，均在 Top 20 之外。 |
| 6 | 3,347 | 11 | IgG 转录本富集的 T/NK 混合簇，样本偏倚 | IGHG1、IGHG4、IGKC 靠前，CD3D 检出 79.1%。3,179 个细胞来自 LUNG_T31（95.0%）。Ig 信号来源待定。 |
| 7 | 3,086 | 25 | 细胞毒 NK（颗粒酶程序高） | FGFBP2、GZMB、SPON2、GNLY 排前四。FCGR3A 也进入 Top 20，两支名称反映相对表达程序。 |
| 8 | 2,879 | 26 | Treg | FOXP3、IL2RA 排前二，CTLA4、TIGIT 入 Top 20。2,288 个来自原 Treg 簇 9。 |
| 9 | 2,790 | 11 | IgA/JCHAIN 转录本富集的 IL7R⁺ T 簇 | IGHA1、JCHAIN 排前二。CD3D、IL7R、JCHAIN 检出率依次为 87.5%、80.1%、54.9%。2,252 个来自原簇 0，LUNG_T08 占 58.5%。Ig 信号来源待定。 |
| 10 | 201 | 24 | 先天淋巴细胞样（ILC/γδ T 候选） | TRDC 检出 52.7%，CD3D 7.0%。KIT（CD117，10.9%）与 NCR2（NKp44，2.5%）支持保留 ILC 样候选，TNFRSF18（GITR）检出 80.6%。SPINK2 和角蛋白 KRT81/KRT86 可能含环境 RNA 或上皮来源信号，来源未经验证，不作为谱系依据。 |
| 11 | 95 | 2 | KIR3DL2⁺ NK 样小簇，样本偏倚 | KIR3DL2、FCGR3A、GNLY、FGFBP2、KLRC2 与 Ig 转录本共列 Top 20。93 个来自原簇 3，94 个来自 LUNG_T31（98.9%）。 |
| 12 | 7 | 5 | 极小簇，谱系待定 | LUNG_N01、LUNG_T20 各 2 个，LUNG_T18、LUNG_T30、LUNG_T34 各 1 个。因仅 7 个排除组成检验，保留原对象和 marker 记录。 |

## 0.8 各簇完整 Top 20

同一行依任务 8 原始 Wilcoxon 排名从左到右排列。簇内外检出率、分数和差异倍数见[原始 marker 表](../results/tables/08_markers_top20.csv)。[计数层的逐簇检出与共检出](../results/tables/08_annotation_detection_counts.csv)可按各行细胞数还原检出率。

| 簇 | 第 1–10 名 | 第 11–20 名 |
|---:|---|---|
| 0 | IL7R、RPS12、RPL32、RPS18、RPL11、RPL13、RPL34、RPL9、RPLP2、EEF1A1 | RPS6、LTB、RPS23、RPL13A、RPL19、RPL30、RPS14、RPS25、TPT1、RPS27A |
| 1 | FCGR3A、KLRF1、FGFBP2、TRDC、TYROBP、SPON2、NKG7、KLRD1、PRF1、GNLY | PLAC8、GZMB、MYOM2、CD247、CLIC3、CCL3、CST7、CTSW、PLEK、CX3CR1 |
| 2 | LMNA、VIM、RGCC、S100A4、FTH1、PLP2、CD52、S100A10、ANXA1、ZFP36L2 | S100A6、EML4、RPLP1、GNA15、SAMSN1、S100A11、COTL1、CD44、RBPJ、PLIN2 |
| 3 | GZMK、DUSP2、CMC1、CCL4、CCL5、CXCR4、GZMA、CRTAM、CD74、CST7 | CCL4L2、PIK3R1、SH2D1A、CD8A、ITM2C、DUSP1、CCL3L3、SRSF7、AC131056.3、YPEL5 |
| 4 | GZMH、TRGC2、NKG7、FGFBP2、CD8B、CD8A、KLRG1、KLRD1、PLEK、PATL2 | CCL5、GZMB、CST7、GNLY、C1orf21、CD3G、CCL4、LYAR、PRF1、S1PR5 |
| 5 | ZNF683、CD8A、CD8B、CCL5、ITM2C、ITGA1、AC002331.1、CD3D、CD52、TMSB4X | SPRY1、DUSP4、LAG3、KLRC1、RGS1、JAML、SH3BGRL3、CD63、AC092580.4、GAPDH |
| 6 | IGLC3、IGKC、IGHG1、IGLC2、IGHG4、IGHG3、CREM、IGLC7、SRGN、RGCC | IGF2、FTH1、LMNA、YPEL5、ATP1B3、CALM2、LDHA、IGHA1、CXCR4、UBC |
| 7 | FGFBP2、GZMB、SPON2、GNLY、TYROBP、NKG7、KLRF1、PRF1、CST7、FCGR3A | KLRD1、IGFBP7、S100B、S1PR5、B3GNT7、CTSW、CYBA、GTF3C1、GZMH、AKR1C3 |
| 8 | FOXP3、IL2RA、TNFRSF4、TNFRSF18、AC133644.2、CTLA4、ICA1、BATF、AC017002.1、DNPH1 | TIGIT、FANK1、TBC1D4、DUSP4、CD27、LAYN、IL1R2、MAGEH1、TNFRSF9、SNX9 |
| 9 | IGHA1、JCHAIN、IGLC2、IGKC、IGHG3、IGHM、IGHG4、IGHA2、IL7R、SCGB3A2 | RPS3A、IGHG1、RPL39、RPS10、EEF1A1、RPLP2、RPL30、RPL41、RPS4X、RPL34 |
| 10 | SPINK2、ADGRG3、B4GALNT1、KIT、PCDH9、KRT81、TTLL10、COL23A1、DLL1、RP11-66N24.6 | KIAA0125、TNFRSF18、TMIGD2、SCN1B、LINC00996、CYP26C1、NCR2、KRT86、A4GALT、SOST |
| 11 | PDE3A、CADM3-AS1、GSG1L、RP11-1C1.6、XX-C2158C6.3、KIR3DL2、IGLC3、FCGR3A、IGKC、GNLY | IGLC2、FGFBP2、IGHG1、B3GNT7、PDCL2、MRGPRG-AS1、CTC-273B12.5、CTD-2525I3.3、RP11-89N17.1、KLRC2 |
| 12 | RP11-461F11.3、RP11-554I8.2、T、RP11-157F20.3、TRABD2B、RP11-680F8.3、TMEM212、RP11-356C4.5、MARVELD3、ZFHX4 | ZNF503-AS1、KRTAP2-3、FNDC5、PLAC8L1、PADI1、ICAM5、RP11-387D10.4、PTPN21、ZNF608、MPP3 |

## 从全图谱边界到原簇 3 的去向

任务 4 全图谱中，Harmony 将作者 NK 细胞连向 T 细胞的邻居权重由 9.88% 提高至 18.55%，提示这处边界可能受过度校正影响。任务 6 用 CD3 与细胞毒标记复核原簇 3，修订为 NK/细胞毒 T 混合簇。任务 8 两套空间均通过样本混合检查，按预先指定的 NK 候选簇纯度优先选择未校正空间（90.71% 对 89.85%）。Harmony 的标记 NK 召回率更高（88.29% 对 56.55%）。[任务 4 决策](decisions.md) · [任务 6 边界复核](06_agreement.md) · [任务 8 空间比较](08_space_decision.md)

原簇 3 的分母为 10,043 个细胞。下表统计细胞被分到哪一个目的簇，三档均沿用同一原簇。0.8 的两个主要 NK 簇共接收 7,643 个，其中 6,968 个（91.17%）满足任务 8 的逐细胞 NK 定义，521 个（6.82%）检出 CD3D。细胞毒 T 目的簇 4 中，原簇 3 成员的 CD3D 检出率为 91.79%。如按标记逐细胞计算，整个原簇 3 有 7,436/10,043（74.04%）满足 NK 定义。其余目的簇按编号保存在[完整去向表](../results/tables/08_original_cluster3_destinations.csv)。

| 分辨率 | 两个主要 NK 目的簇 | 细胞毒 T 目的簇 | 其他去向 |
|---|---|---|---|
| 0.6 | 2、6，共 7,646（76.13%） | 4，共 1,125（11.20%） | 1,272（12.67%） |
| 0.8 | 1、7，共 7,643（76.10%） | 4，共 1,120（11.15%） | 1,280（12.75%） |
| 1.0 | 1、5，共 7,537（75.05%） | 3，共 1,102（10.97%） | 1,404（13.98%） |

## 排除 7 个细胞后的配对组成

先从各样本计数去掉 0.8 簇 12，再按保留簇闭合，使用原来的乘法替零、CLR 和双侧精确 Wilcoxon 符号秩检验。0.8 的 BH 校正覆盖 12 簇。1.0 按相同条码排除，恰好对应簇 16 的全部 7 个细胞，BH 校正覆盖 16 簇。原表保留排除前的 13 簇和 17 簇结果。以下“正常”和“肿瘤”是 10 对配对样本各侧所占 T/NK 比例的中位数。ΔCLR 为患者内肿瘤减正常的中位数。[排除前](../results/tables/08_composition_paired_clr.csv) · [排除后完整检验](../results/tables/08_paired_clr_excluding_7.csv)

| 0.8 簇 | 正常 | 肿瘤 | ΔCLR | BH q | 患者内 CLR 同向数 |
|---|---:|---:|---:|---:|---|
| 1　CD56dim NK | 20.44% | 1.75% | −1.9894 | 0.00586 | 10/10 下降 |
| 7　细胞毒 NK | 3.80% | 0.19% | −2.5292 | 0.00586 | 10/10 下降 |
| 4　细胞毒 T | 12.86% | 3.18% | −1.7881 | 0.00586 | 10/10 下降 |
| 5　Trm 样 CD8 T | 4.17% | 12.83% | +0.8932 | 0.01406 | 9/10 上升 |
| 8　Treg | 1.34% | 12.40% | +2.2733 | 0.00586 | 10/10 上升 |
| 10　先天淋巴细胞样（ILC/γδ T 候选） | 0.27% | 0.51% | +0.7937 | 0.01953 | 9/10 上升 |

簇 10 跨 24 份样本，仅 201 个细胞。肿瘤侧相对占比中位数由 0.27% 升至 0.51%，9/10 对患者的 CLR 同向上升。以稀有群候选发现报告，现有表达证据不足以区分 ILC 与 γδ T。

10 对患者中，每一对在肿瘤侧都呈现两支 NK 和细胞毒 T 的 CLR 降低、Treg 的 CLR 升高。Trm 样 CD8 在 9 对中升高。任务 7 在全细胞大类组成中也观测到 Treg 增加（ΔCLR +0.9083，q=0.01563）。两种分母下的同向结果来自相同患者，可用于讨论肿瘤免疫环境中的组成偏移。对免疫逃逸机制的判断仍需功能证据。任务 7 的配对结果详见本地 `results/tables/07_results.md`。

## 1.0 档的探索性结果

簇 14 暂记作 **CXCL13/CXCR6 富集的 CD4 T（Tfh 样／组织驻留样候选）**。其中 737/810 个细胞（91.0%）在 0.8 档归入 Treg 簇 8，其余来自簇 5、2、0、9（30、24、16、3 个）。簇 14 覆盖 25 份样本，其中 442 个细胞来自 LUNG_T20（54.6%）。

簇 14 中 370 个细胞检出 CXCL13，362 个检出 CXCR6，177 个双阳性（21.9%），59 个同时检出 CD4、CXCL13 和 CXCR6。CXCR5、BCL6、FOXP3 的检出率分别为 0.9%、2.8%、1.0%。与 0.8 档 Treg 簇的重叠提供了考察滤泡调节性 T 细胞（Tfr）样状态的线索，其与 B 谱系富集或三级淋巴结构（TLS）的空间关系仍待检验。排除相同 7 个细胞后，ΔCLR +1.6450，q=0.01042，9/10 对上升。原始 17 簇口径为 +1.6799，q=0.01328。该簇作为分辨率 1.0 的探索性发现报告。

排除后 1.0 档 q<0.05 的簇为 1、2、3、4、5、6、7、14。与原表相比，簇 4 的 q 从 0.07886 变为 0.03906。当前主分析结论按 0.8 档解释。
