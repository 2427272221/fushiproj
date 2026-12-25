# 任务 14｜独立肺腺癌队列中的细胞组成复现

## 计算前约定

问题是同一患者原发肿瘤相对正常肺的细胞组成是否沿三个预期方向变化。Treg 上升、NK 下降、B 谱系上升。仅当独立队列的三个 ΔCLR 均严格同向，且至少两项 BH q < 0.05，才判为复现成功。零效应不算同向。判定只用独立队列，不合并原队列，也不按结果更换队列。

先查指定候选，若均不合格再扩查。要求独立 LUAD、肿瘤和正常肺、可定位患者与组织、可获得能区分三项目标的细胞注释。配对队列至少 5 对，按可核实的有效配对数择多。若有合格配对队列则只纳入成对患者，同患者同组织多份样本先合并细胞计数。仅在完全无配对且两组独立的设计中使用双侧 Mann–Whitney U，此时报告组中位数差，患者内同向率不适用。

两队列都先聚合为 Treg、NK、B 谱系（含浆细胞）和其余四个互斥组分。按样本内四部分作自然对数 CLR，患者内取肿瘤减正常，报告配对差的中位数、双侧精确 Wilcoxon 符号秩检验、三项目标内 BH 校正及预期方向的患者数占全部配对数。其余参与中心化，不参与检验。同向率按预期方向计算，零差留在分母中。所有结论仅指相对组成。

## 候选核查

| 候选与依据 | 样本构成 | 可核实配对 | 注释与取舍 |
|---|---|---:|---|
| [GSE123904](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123904) 的[人源 GSE123902](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123902&targ=gsm&form=text&view=full) | 原发 8 份（含混合组织学）、邻近肺 4 份、转移 5 份，另一个子系列为小鼠 | 3 | GEO 有表达文件，[论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7021003/) 另列注释 H5。即使计入全部正常肺也不足 5 对。 |
| [GSE148071](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE148071&targ=gsm&form=text&view=full) | 晚期 NSCLC 诊断活检 42 份，未发现正常肺组 | 0 | GEO 列出按样本发布的表达文件，未列独立细胞类型表。缺少对照。 |
| [GSE171145](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171145&targ=gsm&form=text&view=full) | 8 位未治疗 LUAD 患者的 9 份肿瘤，无正常肺 | 0 | GEO 提供计数和细胞名，未列独立细胞类型表。缺少对照。 |

### 扩查与样本来源

在 [LuCA 扩展图谱](https://cellxgene.cziscience.com/collections/edb893ee-4066-4128-9aec-5eb2b03f8287) 的 1,283,972 条细胞记录中，先限定 `tissue = lung`、`disease = lung adenocarcinoma`，按研究分别求 `tumor_primary` 和 `normal_adjacent` 的 `donor_id` 交集。以下是可配对的 LUAD 研究。人数按取交集前的各侧去重，不能把多份样本当成多位患者。

| LuCA 研究 | 原发肿瘤人数 | 邻近肺人数 | 配对数 | 取舍 |
|---|---:|---:|---:|---|
| Leader_Merad_2021 | 30 | 24 | 24 | [GSE154826](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154826)，满足条件的最大独立队列 |
| UKIM-V | 12 | 12 | 12 | 奥地利 Innsbruck 的独立手术队列，含 UKIM-V 与 UKIM-V-2 两批 |
| Kim_Lee_2020 | 15 | 11 | 10 | **GSE131907 本身，整项排除** |
| Guo_Zhang_2018 | 10 | 8 | 8 | [T 细胞研究](https://doi.org/10.1038/s41591-018-0045-3)，配对部分未见常规 B cell 标签，无法比较完整 B 谱系 |
| He_Fan_2021 | 5 | 5 | 5 | [EGFR 突变早期 LUAD](https://doi.org/10.1038/s41388-020-01528-0)，可配对，人数较少 |
| Goveia_Carmeliet_2020、Lambrechts_Thienpont_2018、Laughney_Massague_2020 | 各 3、3、8 | 各 3、3、4 | 各 3 | 均低于 5 对，最后一项为已查的 GSE123904 |

另查[同一组织比较单细胞与单核的队列](https://pmc.ncbi.nlm.nih.gov/articles/PMC11166281/)，24 份实验样本来自 4 位患者，未过门槛。既有合格配对队列，不启用非配对检验或仅看方向的降级方案。

**独立性按取材来源判断。** [Salcher 等的资源表与方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC9767679/)把 Kim 和 Leader 分别追溯到 GSE131907 和 GSE154826。[Kim 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC7210975/)为韩国 Samsung Medical Center 队列。[Leader 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC8728963/)和 [GEO 设计说明](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154826&targ=self&form=text&view=full)均说明肿瘤和未受累肺来自纽约 Mount Sinai 同次手术。两研究在图谱中带前缀的患者和样本键均无交集，独立性的主要依据是原始研究、采集医院和入组来源。未将整个整合图谱算作新队列。

**注释的独立性有限。** 使用图谱作者发布的 `ann_fine`。Leader 是扩展集，作者用 scArches 投射至包含 Kim 的核心图谱，再按邻居投票转移标签。样本独立，但注释流程共享参考，不能据此声称盲法独立注释或原始 Leader 团队手工标注。

## 选定队列和锁定规则（计算前）

**主判定仅用 GSE154826 的 24 对。** 三项配对 ΔCLR 中位数必须同时满足 Treg > 0、NK < 0、B 谱系 > 0，且这三项中至少两项的双侧 BH q < 0.05。使用未舍入值。其他分析无权替代主队列或补足显著项。

- [原始样本注释表](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154826/suppl/GSE154826_sample_annots.csv.gz)限人源 LUAD 肿瘤与正常肺，30 位患者中 24 位可配对。LuCA 中纳入的 62 份样本均按样本号、患者号和组织与 GEO 匹配，31 份肿瘤和 31 份邻近肺共 198,390 个细胞。GEO 与图谱的入组患者集合一致。仅使用图谱实际收录的单细胞，不用 GEO 中额外的文库补数。
- 患者内两侧的制备方式匹配。19 对用 CD45 阳性磁珠，4 对用 CD45 阳性分选，1 对兼有去死细胞及 CD2 富集文库。主分析保留全部 24 对，同侧先合计，形成 48 个患者与组织组合。另限 23 对 CD45 富集样本作敏感性分析。免疫富集会改变“其余”的组成，主分析反映回收细胞中的相对组成。
- 再用 [UKIM-V 的 12 对 LUAD](https://pmc.ncbi.nlm.nih.gov/articles/PMC9767679/) 单独检查制备差异。Innsbruck 队列取距肿瘤超过 5 cm 的肺组织作对照，方法记载组织消化、过滤与红细胞裂解，未列 CD45 阳性富集。两批共 24 份样本、86,386 个细胞，与 Kim 和 Leader 来源不同。只作补充，不跨队列合并。
- 原队列沿用任务 7 的手术配对和有效细胞范围（10 对、77,858 个细胞，去掉待复核簇 23–25），重新用 Kim 作者标签构建四组分。Treg 和 NK 严格取 `Cell_subtype` 中的 `Treg` 和 `NK`，B 谱系取 `Cell_type = B lymphocytes`，含浆细胞和该大类内未进一步分型者。余下全入其余，亚型缺失不删细胞。
- **NK 口径**。Kim 粗标签 `NK cells` 中有作者细分为细胞毒 CD8 T 的细胞，也有粗标 T 的细胞被细分为 NK。因此采用上述精细标签。LuCA 计入 `NK cell` 及 `NK cell dividing`，不计 `T cell NK-like`。这和任务 7 的 NK/细胞毒 T 混合簇、任务 8 的 T/NK 内部亚簇都不同。LuCA 的 Treg 取 `T cell regulatory`，B 谱系合并 B、浆细胞及各自分裂态。完整规则见[逐标签映射表](../results/tables/14_annotation_mapping.csv)。
- 各患者每种组织内先把四项计数除以总和。沿用任务 7 乘法替零，每个零替为最小正比例的一半 δ，所有正比例同乘 1 − 零项数 × δ。CLR 为各项自然对数减四项对数均值。双侧符号秩检验去除零差，对并列绝对值用平均秩，按所有正负号组合求精确尾概率。每套分析各自对三项做 BH。患者同向率与三项目标中同向的项数分别报告。

### 正值校验触发的修订（主队列检验前）

首轮计算在 GSE154826 的 CLR 正值校验处停止。24 对中有 1 对的一侧只观察到“其余”，其余三个组分均为零。按上式 δ = 0.5，正组分的剩余质量为 1 − 3 × 0.5 = −0.5，无法取对数。此时尚未得到外部队列的效应、p 或 q。保留原方案和这次修订的提交记录。

1. 以两侧都能按任务 7 规则生成正组成的患者为有效配对，不设事后细胞数阈值。无效侧对应的整对退出，**主判定为 GSE154826 的 23 个有效配对**。CD45 限定分析按相同规则剩 22 对。原队列和 UKIM-V 不受影响。有效配对中四项计数均非零。
2. 为展示这次排除的影响，对原始 24 对另作敏感性分析，每侧四项计数统一各加 0.5 后再闭合、取 CLR。该结果同时反映纳入范围与平滑方式的改变，不能代替主判定。
3. 成功标准、目标方向、检验和三项 BH 家族不变。主队列仍按筛查时选定的 GSE154826，不以任一补充结果改判。
