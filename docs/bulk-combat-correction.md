# bulk-combat-correction 详细介绍

> 状态：v1定稿（A级，95/100，见文末打分）
> 定稿日期：2026-07-14
> 对应源码：`D:\bulkrnaproject\bulk-combat-correction\`

---

## 1. 这个skill解决什么问题

多个GEO数据集合并到一起做分析时，"数据集来源不同"本身会在表达矩阵里制造一个和真实生物学信号混在一起的技术性差异（batch effect）——不同芯片平台、不同测序批次、不同实验室处理流程，都会让样本按"来自哪个数据集"而不是按"实验分组"聚在一起。这个skill用ComBat/ComBat-seq把这种技术性差异矫正掉，同时**明确拒绝自己判断"该不该矫正"**——矫正的合理性完全取决于batch和实验分组(group)是不是被混淆了，这是必须让用户知情决定的判断，不是脚本可以替用户做的事。

### 什么时候会触发
- 多个GEO数据集合并后（`sample_metadata.tsv`的`batch`列有多个真实值），要做DEG分析前先矫正
- 用户明确要求"ComBat"、"批次矫正"、"去除batch效应"

### 什么时候不会触发
- 单数据集项目（`batch`列全是NA或只有一个值）——按契约设计，这种情况下没有东西可矫正
- 不会在没有和用户过一遍判断清单之前就自动开始矫正

---

## 2. 核心能力一览

| 能力 | 说明 |
|---|---|
| 兼容性预检查 | 物种一致性、数据形态一致性（raw counts vs 已标准化）、样本ID匹配、平台一致性（如果metadata里有平台信息列） |
| batch×group混淆分类 | 生成交叉表，分类成`not_confounded`/`partially_confounded`/`fully_confounded`三种，只报告不替用户做决定 |
| ComBat vs ComBat-seq自动选型 | 按数据形态派发，方法和数据类型不匹配时直接拒绝（不静默跑出无意义结果） |
| 矫正前后PCA强制留痕 | 不是可选项，矫正前应该看到样本按batch聚集，矫正后应该看到按group聚集 |
| 输出契约直接衔接下游 | 写入`02_batch_corrected/`，`bulk-deg-analysis`已经预留了"优先读这里"的逻辑，不需要额外胶水代码 |

---

## 3. 文件清单详解

```
bulk-combat-correction/
├── SKILL.md
├── references/
│   └── correction-decision-checklist.md
├── scripts/
│   ├── run_combat_correction.R
│   └── plot_batch_pca.R
└── tests/
    └── test_bulk_combat_correction.R
```

### 3.1 `SKILL.md`

7步workflow：定位输入（固定从`01_expression_matrix/`读，绝不读自己的输出目录`02_batch_corrected/`）→ 确认batch确实需要矫正 → Step1兼容性预检查 → Step2混淆检查 → Step3方法选型 → Step4矫正前后PCA → 写输出。核心原则写在最前面："这个skill做的最关键的事是不自动决定该不该矫正"。

### 3.2 `references/correction-decision-checklist.md` —— 判断清单，不是死规则

这是这个skill的灵魂文档，四步展开：

1. **兼容性预检查**：物种、平台类型、数据形态、基因重叠度——任何一项不过关就停下，不进入第2步
2. **batch×group混淆判断**：这是最关键的一步。如果每个batch里只有一种group（完全混淆），ComBat没法区分"这是batch差异"还是"这是真实生物学差异"，会把两者一起矫正掉——这种情况必须明确告诉用户，让用户自己决定要不要继续，不能悄悄矫正
3. **方法选型**：raw counts用`ComBat_seq()`，已标准化值用`ComBat()`，不能按用户喜好选
4. **矫正前后PCA**：强制要求，而且文档里记录了一个**真实测试中发现的现象**——两个样本量差异悬殊的批次（20 vs 58）矫正后，batch分离消失了，但小批次的组内变异几乎被压缩成一个点。这不是bug，是ComBat经验贝叶斯收缩的正常行为，但文档里明确提醒："batch分离消失"不能单独作为"矫正效果好"的证据，还要看小批次是否保留了合理的组内变异

### 3.3 `scripts/run_combat_correction.R`

| 函数 | 作用 |
|---|---|
| `detect_data_type(mat)` | 整数性+数值范围启发式判断raw counts还是processed值（家族里第4次重新实现同一个逻辑——每个skill独立实现，只共享数据契约，不共享代码） |
| `check_compatibility(mat, meta, platform_col)` | Step1预检查，返回`$issues`（阻塞性，任何一条不过关就停）和`$warnings`（提醒性，比如平台不一致，不阻塞但必须让用户知道）分开的两类问题 |
| `check_batch_group_confounding(meta)` | Step2交叉表+分类，只报告分类结果（`not_confounded`/`partially_confounded`/`fully_confounded`），不替用户做"要不要继续"的决定 |
| `run_combat(mat, meta, method)` | Step3方法派发：raw counts→`ComBat_seq()`，processed→`ComBat()`；方法和数据类型对不上就`stop()`拒绝执行 |
| `write_corrected_contract()` | 写入`02_batch_corrected/`，和`bulk-geo-data-prep`的输出同一套契约格式 |
| `append_combat_manifest()` | 追加审计记录 |

### 3.4 `scripts/plot_batch_pca.R`

`plot_batch_pca(mat, meta, out_path, title)`——用batch上色、group用点形状区分，同一张图里能同时看出两种聚集模式。如果矩阵看起来像raw counts会自动先做log2(x+1)变换再跑PCA（否则少数高表达基因会主导PCA，掩盖真实结构）。

### 3.5 `tests/test_bulk_combat_correction.R`

16个断言，纯合成数据，覆盖：
1. `detect_data_type`——raw/processed判断
2. `check_compatibility`——单batch项目报issue、样本ID不匹配报issue、跨平台报warning（不阻塞）、平台信息缺失时明确说"没法自动检查"
3. `check_batch_group_confounding`——三种分类（not/partially/fully confounded）都验证到
4. `run_combat`——方法与数据类型不匹配的双向拒绝逻辑；raw counts自动派发到`ComBat_seq()`并真实跑通

真实的`ComBat()`/`ComBat_seq()`执行效果在合成数据测试之外单独用真实多数据集项目验证（见第4节）。

---

## 4. 真实数据验证：GSE3524 + GSE13601

这次验证过程中有几个值得记录的真实发现，不是纯粹跑通了事：

- **两个数据集实际上是不同的Affymetrix芯片平台**（GSE3524是GPL96/HG-U133A，GSE13601是GPL8300/HG-U95Av2），这正好是`check_compatibility()`的平台警告要捕捉的场景。也因此发现`bulk-geo-data-prep`的`map_gene_ids()`原本只支持`org.*.eg.db`的keytype，不支持芯片探针ID——这次是用测试脚本里的一次性代码（`hgu133a.db`/`hgu95av2.db`探针映射）绕过的，没有把探针ID映射写进`bulk-geo-data-prep`的正式脚本（芯片平台支持仍是已知空白，写进了它的docstring里）
- **发现`bulk-geo-data-prep`确实"只有文档、没有代码"的一个缺口**：`SKILL.md`一直说"支持合并多个GEO数据集"，但实际没有合并函数——借着这次真实测试的机会，往`fetch_geo_expression.R`里补上了`merge_geo_datasets()`（交集基因、设置batch标签、报告每个数据集因交集丢弃了多少基因），并补了回归测试
- **发现`parse_characteristics()`遗漏了`source_name_ch1`这个标准GEO字段**：GSE13601的分组信息（Tumor/Normal/LN）实际记录在`source_name_ch1`里，而不是`characteristics_ch1.*`——这是标准字段，不是个别数据集的怪癖，所以直接修进了`parse_characteristics()`（同时明确不去解析`title`这种自由文本字段，GSE3524的分组信息就只存在于`title`后缀里，这种情况按设计原则应该是"停下来问用户"，而不是让通用代码去猜标题格式）
- **矫正前后PCA清楚显示了batch效应及其矫正效果**：矫正前GSE3524（20样本）在PC1上和GSE13601完全分离；矫正后分离消失，但也观察到了上面提到的"小batch方差被过度收缩"现象，已经写进参考文档

---

## 5. 输出契约

```
project_root/02_batch_corrected/
├── expression_matrix.tsv   # 矫正后，格式和bulk-geo-data-prep的契约一致
├── sample_metadata.tsv     # 原样透传，矫正不改变样本元数据
├── pca_before.png
└── pca_after.png
```

`bulk-deg-analysis`的workflow第1步已经预留了"优先找`02_batch_corrected/`"的逻辑，衔接不需要额外改动。

---

## 6. 已知局限

- 微阵列芯片探针ID到基因的映射（本次测试靠临时代码绕过）尚未成为`bulk-geo-data-prep`的正式能力，如果以后要正式支持芯片数据的skill家族流程，这里需要补上
- 平台一致性检查依赖`sample_metadata.tsv`里有一个平台标识列，这不是契约的强制列，很多真实项目里可能压根没有这个信息，届时只能提示"没法自动检查"

---

## 7. 打分（对照开发计划书第5节）

| 维度 | 权重 | 得分 | 说明 |
|---|---|---|---|
| 功能价值 | 30 | 28 | 触发边界清晰；用真实的跨平台、混淆分类、不等批次量三种复杂情形都验证过 |
| 稳定性 | 30 | 28 | issues/warnings分层设计、方法不匹配拒绝执行、16个回归测试断言、真实数据端到端验证 |
| 易操作性 | 20 | 19 | SKILL.md 120行；报错信息具体 |
| 安全性（红线） | 20 | 20 | 全程本地文件操作，不需要联网，无凭证、无注入风险 |
| **总分** | | **95** | **A级** |

安全红线自查全部通过。这是家族里第一个完全不需要网络访问的skill（比GO/KEGG都要干净）。
