# bulk-deg-analysis 详细介绍

> 状态：v1.1定稿（A级，97/100，见文末打分）
> 定稿日期：2026-07-13（v1.1：补充manifest交叉校验+样本量感知的方法选择）
> 对应源码：`D:\bulkrnaproject\bulk-deg-analysis\`

---

## 1. 这个skill解决什么问题

拿到`bulk-geo-data-prep`产出的（或用户自己准备的、同样格式的）表达矩阵+样本元数据后，下一步永远是"到底该用哪个方法做差异表达、怎么保证跑出来的结果站得住脚"。DESeq2/edgeR/limma三个包各自假设的数据分布不一样——原始counts和已经归一化的芯片intensity值如果方法选错，不会报错，只会安静地产出一份"看起来正常、实际统计学意义上无效"的结果表。

`bulk-deg-analysis`的职责：判断数据类型、选对方法、跑差异表达、产出契约格式的`deg_results.tsv`+火山图/MA图，交给`bulk-enrichment-analysis`和`bulk-ppi-network`使用。**它不做生物学解读**——只报告统计量，不猜"这个基因为什么显著"。

### 什么时候会触发
- 已有`expression_matrix.tsv`+`sample_metadata.tsv`（不管是不是`bulk-geo-data-prep`产出的，只要符合契约格式），要做组间差异表达
- 用户明确要求跑DESeq2/edgeR/limma
- 要火山图/MA图

### 什么时候不会触发（明确反例）
- FASTQ/BAM处理（不在这个skill范围）
- GEO数据获取（那是`bulk-geo-data-prep`的事，这个skill假设契约文件已经存在）
- 通路/网络层面的结果解读（那是`bulk-enrichment-analysis`/`bulk-ppi-network`读这个skill的输出去做的事）

---

## 2. 核心能力一览

| 能力 | 说明 |
|---|---|
| 数据类型判定：manifest优先，数值启发式交叉校验 | 如果传入`project_root`，优先读`bulk-geo-data-prep`已经记录在`project_manifest.json`里的`data_source`作为权威信号，本地数值启发式（整数性+数值范围）降级为交叉校验；两者矛盾直接报错，不会静默选一个 |
| 方法选择同时看数据类型和样本量 | raw counts+每组样本数<10 → DESeq2（少样本下跨基因离散度收缩更稳）；raw counts+每组样本数≥10 → limma-voom（速度快，大样本下计数分布趋近正态）；已处理intensity数据 → limma。三者的完整对比（统计模型/适用场景/速度/异常值处理/fold change收缩/复杂设计灵活性）见`references/method-selection.md` |
| 方法误用硬拦截 | 如果数据被判定为"已处理"但用户坚持要用DESeq2/edgeR，直接报错拒绝执行，不会"照做但结果无效"；数据类型判断本身不接受用户偏好覆盖，但样本量驱动的方法默认值允许用户按具体理由（比如就是想要DESeq2的异常值处理能力）覆盖 |
| 跨方法归一化一致性 | 不管最终跑哪个方法，统一先用DESeq2的size factor算好归一化基准，保证同一份数据换方法跑结果仍可比 |
| 低表达基因过滤 | 用edgeR的`filterByExpr()`（业界标准做法，自动考虑文库大小和分组样本数），在检验之前过滤，不是检验完了再筛结果表 |
| 多因素设计支持 | `sample_metadata.tsv`的`batch`列如果有真实值（非全NA），自动纳入design公式作为协变量；全NA的话不会被误当成一个真实变量塞进模型 |
| 多组比较的显式选择 | `group`列可能有超过2个水平（比如GSE52778的4臂给药设计），不会自动跑所有两两组合，必须显式指定`comparison=c(A,B)` |
| 契约强校验 | 分析前校验`gene_id`唯一性、`sample_id`两表匹配；写文件时校验`(comparison, gene_id)`不重复，重跑同一个comparison是替换不是重复追加 |
| 落盘留痕 | 结果表+火山图+MA图全部落盘为文件，且往`project_manifest.json`追加运行记录 |

---

## 3. 文件清单详解

```
bulk-deg-analysis/
├── SKILL.md
├── references/
│   └── method-selection.md
├── scripts/
│   ├── run_deg_analysis.R
│   └── plot_deg_results.R
└── tests/
    └── test_bulk_deg_analysis.R
```

### 3.1 `SKILL.md` —— 入口文件

包含：
- YAML frontmatter：`description`（触发/反例场景）+ `compatibility`（DESeq2/edgeR/limma/jsonlite依赖，**无需联网**，这一点比`bulk-geo-data-prep`更简单）
- 8步workflow（定位输入 → 契约校验 → 判断数据类型和方法 → 确认比较对象 → 过滤低表达 → 算size factor → 跑分析 → 写输出）
- 输出契约精确定义
- "常见坑"清单（5条，含DESeq2/edgeR显著基因数量可能差异巨大这条重要提醒）
- 每个脚本文件的函数索引

### 3.2 `references/method-selection.md` —— 方法选择决策树

这是`SKILL.md`第3步引用的详细参考，核心内容：

1. **数据类型判定**：整数性+数值范围两条判据（和`bulk-geo-data-prep`的`looks_like_raw_counts()`思路一致，但独立实现——家族里的skill之间只通过数据契约文件通信，不共享R代码）
2. **方法选择表**：raw counts+简单设计→DESeq2（默认）；raw counts+用户明确要edgeR→可选；raw counts+多因素设计→DESeq2复杂design或limma-voom；已处理intensity数据→只能limma
3. **归一化一致性**：不管最终跑哪个方法，都先用`DESeq2::estimateSizeFactorsForMatrix()`算好size factor
4. **过滤时机**：用`edgeR::filterByExpr()`在检验前过滤，不是检验后筛结果
5. **多因素设计**：`batch`列有真实值才纳入design，全NA时必须排除（不排除会因为常数协变量报错或产生错误设计矩阵）
6. **比较对象选择**：多水平`group`列必须显式询问用户要比较哪两组

文末有一条**本轮测试中发现的重要统计学说明**（见第6节详述）：DESeq2和edgeR在同一份数据上，log2FC可能高度一致（相关系数>0.999）但显著基因数量差异巨大——这是edgeR的QL F检验在小样本量下的真实、有文献记载的保守特性，不是bug，不能靠"哪个方法出的显著基因多就用哪个"来处理。

### 3.3 `scripts/run_deg_analysis.R` —— 核心分析逻辑

| 函数 | 作用 |
|---|---|
| `validate_contract_input(expr_df, meta)` | 分析前校验：`gene_id`唯一性、`sample_metadata`必须列存在、两表`sample_id`一致，任何一项不满足直接`stop()`报出具体差异 |
| `detect_data_type(mat, sample_frac)` | 整数性+数值范围判断raw counts vs processed；空矩阵直接报错（不会静默返回错误判断） |
| `read_manifest_data_type(project_root)` | **v1.1新增**——读`project_manifest.json`里`bulk-geo-data-prep`记录的`data_source`，映射成raw_counts/processed；同一project有多个accession且判断冲突（比如一个raw一个processed混在一起）时直接报错，不静默选一个 |
| `resolve_data_type(mat, project_root)` | **v1.1新增**——manifest有记录就以它为准，同时和`detect_data_type()`的数值启发式交叉校验，两者矛盾就报错（可能是矩阵被后期改过，或启发式被已经四舍五入成整数的TPM值骗过），没有manifest时退化成只用数值启发式 |
| `filter_low_expression(counts, group)` | 包装`edgeR::filterByExpr()`，按分组过滤低表达基因 |
| `compute_size_factors(counts)` | 包装`DESeq2::estimateSizeFactorsForMatrix()` |
| `build_design(meta, group_col, comparison, batch_col)` | 把`comparison`的参照组relevel到第一位，构建design matrix，返回可以直接用于DESeq2/edgeR/limma三种方法的`coef_name`；`batch`全NA时自动不纳入design |
| `run_deseq2()` / `run_edger()` / `run_limma()` | 三个方法各自的执行函数，统一返回契约格式的data.frame。**本轮修复的关键bug**：`run_edger()`和`run_limma(voom=TRUE)`最初直接把DESeq2的size factor赋给edgeR的`norm.factors`/voom的`lib.size`，但DESeq2 size factor本身已经包含了文库大小的影响，直接赋值等于把文库大小效应算了两次（近似平方），会把几乎所有显著性压没——已修复为先除掉原始文库大小的比例分量，只保留成分偏差（composition bias）部分 |
| `LARGE_COHORT_MIN_GROUP_N`（常量，值10） | **v1.1新增**——样本量阈值：raw counts数据比较的两组里，较小那组的样本数低于这个值默认用DESeq2，达到或超过则默认limma-voom |
| `run_deg_analysis(expr_df, meta, group_col, comparison, batch_col, method, project_root)` | 主编排函数：校验 → `resolve_data_type()`判定数据类型（manifest+数值交叉校验）→ **v1.1**：数据类型为raw_counts时按`comparison`两组里较小的样本量决定默认方法（DESeq2 vs limma-voom），已处理数据默认limma → （数据类型与方法冲突则报错）→ 过滤 → 算size factor → 分发到对应方法，返回结果并挂上`data_type`/`method_used`/过滤前后基因数等attribute供调用方检查 |
| `write_deg_contract(result, project_root)` | 写`deg_results.tsv`；已有文件时按`comparison`替换旧结果（不是无脑追加成重复行），写前校验`(comparison, gene_id)`唯一性 |
| `append_deg_manifest(entry, project_root)` | 追加`project_manifest.json`记录，逻辑与`bulk-geo-data-prep`的`append_project_manifest()`一致（各自独立实现，不共享代码） |

### 3.4 `scripts/plot_deg_results.R` —— 可视化

| 函数 | 作用 |
|---|---|
| `volcano_plot(result, out_path, padj_threshold, log2fc_threshold)` | log2FC vs -log10(padj)，按阈值给点上色（红=上调显著，蓝=下调显著，灰=不显著），写PNG |
| `ma_plot(result, mean_expr, out_path, padj_threshold)` | 平均表达量 vs log2FC。**设计要点**：`mean_expr`是单独传入的具名向量，不从`result`里取列——因为`deg_results.tsv`的契约格式是固定的7列，不能为了画图往里塞`mean_expr`这种非契约列，调用方（`run_deg_analysis()`用过的过滤后矩阵）自己算`rowMeans()`传进来 |

### 3.5 `tests/test_bulk_deg_analysis.R` —— 回归测试套件

用`testthat`写的合成数据测试，跑法：
```bash
cd bulk-deg-analysis && Rscript -e 'testthat::test_file("tests/test_bulk_deg_analysis.R")'
```
当前42个断言全部通过，其中最关键的一块不只是"跑了不报错"，而是**真的模拟了一批已知真实差异表达的基因（负二项分布模拟，20个真DE基因+180个非DE基因，4倍差异），验证`run_deg_analysis()`能不能把这批已知信号找回来**（要求已知DE基因里80%以上要显著、非DE基因里显著比例要低于20%、方向要对）——这比单纯检查"函数没崩溃"严格得多，是针对统计分析类脚本更合适的回归测试方式。

其余测试覆盖：数据类型判别、契约校验的三种报错、`filterByExpr`过滤、size factor计算、design构建（含批次全NA时正确排除）、方法与数据类型不匹配时的报错、`write_deg_contract`的追加/替换/去重逻辑、绘图函数确实落盘出非空文件。**v1.1新增**：`read_manifest_data_type()`对单/多accession、一致/冲突几种manifest场景的分类是否正确、`resolve_data_type()`在有/无manifest、一致/冲突时的行为是否正确、`run_deg_analysis()`按样本量在小队列（n=4/组→DESeq2）和大队列（n=12/组→limma-voom）之间正确切换默认方法、以及显式指定method时能否正确覆盖样本量驱动的默认值。

---

## 4. 输出契约

```
project_root/
├── 01_expression_matrix/ 或 02_batch_corrected/   # 输入来源，优先用02（如果bulk-combat-correction跑过）
├── 03_deg_results/
│   ├── deg_results.tsv              # gene_id, gene_symbol, log2FC, pvalue, padj, comparison, method
│   ├── volcano_{comparison}.png
│   └── ma_{comparison}.png
└── project_manifest.json            # 追加一条本次运行记录
```

多个comparison的结果累积在同一个`deg_results.tsv`里，靠`comparison`列区分，不是每个comparison单独一个文件——`bulk-enrichment-analysis`/`bulk-ppi-network`读这一个文件按`comparison`筛选即可。

---

## 5. 已知局限

- 目前只用**一个真实数据集**（GSE52778，人类，`bulk-geo-data-prep`的真实输出）做了端到端验证，多因素设计（真实`batch`协变量）目前只在合成数据上验证过，还没有真实的多数据集+批次矫正场景可用（等`bulk-combat-correction`做出来后应该补一次真实的衔接测试）
- `limma_voom`路径（多因素raw counts走limma框架，以及大队列样本量场景）逻辑已实现并通过合成数据测试，但还没有真实的大样本量/多因素raw counts数据集验证过
- DESeq2的`lfcShrink()`（apeglm/ashr做fold change收缩）目前未接入，`run_deseq2()`返回的是未收缩的MLE log2FC——这是已知的未来可扩展点，不是被误以为已经处理好的隐藏缺口，已在`references/method-selection.md`的方法对比表里明确标注

---

## 6. 本轮定稿过程中发现并修复的问题

用真实数据（GSE52778, Dexamethasone vs Untreated）交叉验证DESeq2/edgeR/limma-voom三种方法时，发现一处真实bug：

**size factor到edgeR/voom归一化参数的转换公式错误**：DESeq2的size factor本身已经把"文库大小差异"和"RNA组成偏差"两者合并编码成一个数。最初的实现直接把size factor（重新中心化到几何均值1）赋给edgeR的`norm.factors`，但edgeR的`norm.factors`语义上是叠加在`lib.size`（默认=原始文库大小）**之上**的一个独立的成分偏差校正——直接赋值等于把文库大小效应应用了两次（约等于平方），实测中把DESeq2能找到的2110个显著基因（padj<0.05）压到edgeR只能找到0个。修复方法：先把size factor除以"仅由原始文库大小决定的比例分量"，只保留成分偏差部分再赋给`norm.factors`；`limma-voom`的`lib.size`参数同理修复。

修复后log2FC相关系数从0.997提升到0.9996，确认两个方法在效应量层面高度一致。但即便如此，edgeR在这份数据上仍然只找到0个padj<0.05的显著基因，而DESeq2找到2110个——深入排查后确认这**不是bug**，而是edgeR的QL F检验在小样本量（n=4/组）下对极端小p值天然更保守（有限自由度的F分布本身限制了p值能有多极端），用`glmQLFit(robust=TRUE)`重新验证过（dispersion prior几乎不变：2.42-2.58），排除了是dispersion收缩参数设置问题。这条结论已经写进`references/method-selection.md`作为使用两个方法交叉验证时的重要说明，避免以后被误判成"又一个bug"去瞎修。

**v1.1：方法选择逻辑本身有设计缺口，用户review后指出并确认修复方向**——最初的`detect_data_type()`是纯数值启发式，每次分析都从矩阵数值里重新猜数据类型，完全没有读取`bulk-geo-data-prep`早就记录在`project_manifest.json`里的`data_source`字段，白白浪费了上游已有的、更可靠的信息，也没有交叉校验的机会。同时，方法选择只看数据类型（raw/processed），完全没考虑样本量——用户指出边样本量小（<10/组）该用DESeq2/edgeR、样本量大（几十到上百）该用limma-voom（更快，且大样本下计数分布趋近正态），这条现实中很重要的判断标准之前完全没有实现。修复：新增`read_manifest_data_type()`+`resolve_data_type()`，manifest记录优先、和数值启发式交叉校验，矛盾就报错；新增`LARGE_COHORT_MIN_GROUP_N`（阈值10）驱动的样本量感知方法选择。同时把用户提供的完整方法对比信息（统计模型、适用样本规模、速度、异常值处理能力、fold change收缩方案、复杂设计灵活性）整理进`references/method-selection.md`的对比表，这样以后Claude Code手动帮用户选方法时也有据可查，不只是自动选择逻辑用得上。真实数据（GSE52778，project_manifest.json里`data_source=ncbi_generated`）重新跑过一遍，确认manifest交叉校验能正确通过、结果和之前一致，无回归。

---

## 7. 打分（对照开发计划书第5节）

| 维度 | 权重 | 得分 | 说明 |
|---|---|---|---|
| 功能价值 | 30 | 28 | 触发场景和反例边界清晰；多因素设计、多组比较选择、数据类型误用拦截、manifest交叉校验、样本量感知方法选择均已实现并测试；真实数据仅验证过GSE52778一个数据集（且只是小样本量场景，大队列limma-voom路径还没有真实数据验证过） |
| 稳定性 | 30 | 30 | 契约强校验、失败报出具体原因；42个断言的回归测试，核心测试验证的是"能否找回已知的模拟DE信号"而非仅"不崩溃"；本轮发现并修复了一个真实的统计学归一化bug，以及一个方法选择逻辑本身没用上已有可靠信息的设计缺口 |
| 易操作性 | 20 | 19 | SKILL.md 148行，远低于500行上限；报错信息具体可操作 |
| 安全性（红线） | 20 | 20 | 无eval/system/install.packages等注入风险；**无需任何网络访问**（比bulk-geo-data-prep更简单，攻击面更小）；无硬编码凭证；文件操作限定在project_root内；manifest审计记录完整 |
| **总分** | | **97** | **A级** |

安全红线自查（计划书第6节）全部通过，无一票否决项。
