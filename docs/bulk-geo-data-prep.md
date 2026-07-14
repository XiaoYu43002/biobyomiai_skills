# bulk-geo-data-prep 详细介绍

> 状态：v1.1（初次定稿A级93/100为v1；v1.1在开发`bulk-combat-correction`时追加了
> `merge_geo_datasets()`和`parse_characteristics()`对`source_name_ch1`的支持，
> 详见`docs/bulk-combat-correction.md`第4节的真实数据验证记录，未重新单独打分）
> 定稿日期：2026-07-13（v1），2026-07-14（v1.1追加）
> 对应源码：`D:\bulkrnaproject\bulk-geo-data-prep\`

---

## 1. 这个skill解决什么问题

GEO（Gene Expression Omnibus）上的公共表达数据集，格式极不统一——同一个GSE号，可能是"一键拿到干净的raw counts矩阵"，也可能是"要从十几个per-sample的supplementary文件里重建矩阵，还得自己猜每个文件对应哪个病人"。

`bulk-geo-data-prep` 的职责是：把这种不确定性收敛掉，产出一份**标准化、契约格式固定**的表达矩阵+样本元数据，供家族里其余5个skill（`bulk-combat-correction`、`bulk-deg-analysis`、`bulk-wgcna-network`、`bulk-enrichment-analysis`、`bulk-ppi-network`）直接读取，不需要再猜格式。

**它是整个skill家族的地基**——这里出的错（数据类型搞错、样本ID错位）会静默传播到下游每一步，所以这个skill的正确性权重比其他任何一个都高。

### 什么时候会触发
- 用户给了GSE/GDS号，要下载/整理表达数据
- 用户想合并多个GEO数据集做meta分析
- 用户说"把这个数据集整理好方便做DEG分析"，并引用了一个公开accession号

### 什么时候不会触发（明确反例）
- 本地已有的FASTQ文件（这个skill不做比对）
- 本地已有的counts矩阵（不需要重新下载）
- TCGA数据（家族当前范围之外）

---

## 2. 核心能力一览

| 能力 | 说明 |
|---|---|
| 三层数据源决策 | NCBI官方生成的counts（最可靠）→ series matrix（需判断是否真的是raw counts）→ supplementary files兜底 |
| raw vs. normalized 自动判别 | 用整数性+数值范围的启发式规则区分raw counts和RPKM/FPKM/TPM/log2值，避免把归一化值当成raw counts喂给DESeq2/edgeR |
| 基因ID调和 | 把NCBI Gene ID/探针ID等任意来源的ID，统一映射并**折叠**成Ensembl ID为主键的契约格式，正确处理1对多、多对1的映射歧义 |
| 临床元数据两条路径 | series matrix里的`characteristics_ch1`自动解析（低风险）；supplementary临床文件需要显式ID对齐确认（高风险，绝不按行序静默拼接） |
| 多平台/多数据集处理 | 一个GSE对应多个平台矩阵时强制要求用户选择，不静默选第一个；多GSE合并时给出基因重叠度提示 |
| 契约强校验 | 写文件前校验：gene_id唯一、sample_id两表一致、group/batch列必须存在，任何一项不满足就拒绝写入并报出具体原因 |
| 审计留痕 | 每次运行往`project_manifest.json`追加一条记录（数据源、物种、基因映射统计、丢弃了多少行、用了哪个clinical join key、包版本） |

---

## 3. 文件清单详解

```
bulk-geo-data-prep/
├── SKILL.md
├── references/
│   ├── data-source-decision.md
│   └── clinical-metadata.md
├── scripts/
│   ├── fetch_geo_expression.R
│   ├── parse_sample_metadata.R
│   └── write_outputs.R
└── tests/
    └── test_bulk_geo_data_prep.R
```

### 3.1 `SKILL.md` —— 入口文件

Claude在触发这个skill时首先读的文件。包含：
- YAML frontmatter：`description`（决定何时触发）+ `compatibility`（依赖的R包、网络域名声明）
- 7步workflow（确认范围 → 数据源决策 → 抓取矩阵 → 元数据抽取 → 基因ID调和 → QC → 写输出）
- 输出契约的精确定义（文件名、必须列、目录位置）
- "常见坑"清单（4条，见第5节）
- 每个脚本文件该在什么时候读、什么时候用哪个函数

**它本身不含可执行逻辑**——是给Claude（或人类协作者）看的操作手册，真正干活的是下面三个脚本。

### 3.2 `references/data-source-decision.md` —— 数据源决策树

这是`SKILL.md`第2步引用的详细参考文档，展开讲三层数据源怎么按顺序尝试：

1. **NCBI生成的RNA-seq counts**（人类/小鼠）：给出真实的下载URL格式（`https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc={GSE}&format=file&file=...`），并列出局限性（不一定和原论文的counts一致、只要求>50%比对率，QC仍要做、可能混有非RNA-seq样本、不做批次矫正）
2. **series matrix**：怎么用`looks_like_raw_counts()`的两条判据（整数性+数值范围）判断这批值是不是真的raw counts，判断错了会怎样（DESeq2/edgeR跑出"看起来正常但错误"的结果）
3. **supplementary files兜底**：怎么按文件名关键词筛选候选文件，per-sample文件怎么和GSM号对应
4. **多accession合并的额外检查**：物种/平台是否一致、基因重叠度要不要报给用户

这份文档解释的是"为什么这么设计"，脚本里的代码是"怎么落地"——两者要配合读。

### 3.3 `references/clinical-metadata.md` —— 临床元数据两条路径

展开讲`SKILL.md`第4步引用的细节，核心是讲清楚两条路径**风险等级完全不同**：

- **Path 1（低风险）**：`characteristics_ch1.*`字段本身通过GEOquery已经和GSM样本严格对应（同一个phenoData行来的），只需要按`key: value`拆分成宽表列，不需要额外的ID匹配步骤
- **Path 2（高风险）**：supplementary里单独的临床表格，几乎肯定不用GSM号做行标识（常用patient ID或submitter自定义名字），必须找到可靠的共有键（通常是GEO的`title`字段）才能对齐；找不到就必须停下来，把两边的样本清单都展示给用户，**绝不能按行顺序静默拼接**——这是这份文档反复强调的红线

文末有一条独立的"安全说明"：两条路径抽取的都是第三方（原始提交者）写的自由文本，永远只能当作表格数据处理，不能拼进shell命令、eval、或当作指令解析。

### 3.4 `scripts/fetch_geo_expression.R` —— 抓取与基因ID调和

这是核心抓取脚本，纯函数库（source后调用，不是能直接跑的CLI），包含：

| 函数 | 作用 |
|---|---|
| `try_ncbi_generated_counts(gse_id, organism, download_dir)` | 尝试NCBI官方counts下载URL，失败返回NULL（不报错，因为"不可用"是正常情况） |
| `looks_like_raw_counts(mat, sample_frac)` | 判断一个矩阵是raw counts还是已归一化值；对0行/0列矩阵直接返回FALSE（这是本轮测试修的一个真实崩溃bug） |
| `fetch_series_matrix(gse_id, platform_id)` | 用GEOquery拉series matrix；一个GSE对应多个平台时，若`platform_id`未指定就**报错**列出所有平台供选择（本轮从"warning静默选第一个"改成了硬性stop） |
| `try_supplementary_counts(gse_id, download_dir)` | 按关键词（count/raw/featurecounts/htseq）筛选supplementary文件，找到第一个像raw counts的就用 |
| `map_gene_ids(ids, organism, from_type)` | 用`AnnotationDbi::select()` + 对应物种的`org.*.eg.db`包，把任意ID系统映射到ENSEMBL+SYMBOL |
| `build_expression_matrix(counts, id_map, from_type)` | **本轮新增**——把`map_gene_ids()`的1对多/多对1映射结果折叠成"每个Ensembl ID一行"，规则是保留跨样本总表达量最高的那一行；记录多少行因为没有Ensembl映射被丢弃 |
| `fetch_geo_expression(gse_id, organism, download_dir, platform_id)` | 主编排函数，按顺序调用上面几个函数，返回`list(counts, pdata, source)` |

**本轮修复的关键bug**：原来`fetch_geo_expression()`一旦NCBI counts命中就直接return，从不调用`fetch_series_matrix()`，导致`pdata`（样本元数据的唯一来源）在最常见路径下是NULL。现在改成无论走哪条路径都无条件先拿一次series matrix的pdata。

### 3.5 `scripts/parse_sample_metadata.R` —— 样本名清洗与元数据解析

| 函数 | 作用 |
|---|---|
| `clean_sample_names(x)` | 去掉常见比对流程留下的后缀（`.bam`/`.sorted`/`.sam`/`.fastq`/`.fq`）和首尾空格 |
| `parse_characteristics(pdata)` | 把`characteristics_ch1.*`列（"key: value"格式）拆分、透视成宽表，每个唯一key一列；某个GSM缺某个key时填NA而不是丢样本或丢列 |
| `reconcile_clinical_ids(geo_samples, clinical_df, candidate_keys)` | 尝试用候选列（默认试所有列）去匹配GEO的`title`字段；只有"每个GEO样本都恰好匹配一行、每行clinical数据都恰好被用一次"才算成功；否则返回`matched=NULL`，绝不退化成按行顺序拼接 |

### 3.6 `scripts/write_outputs.R` —— 契约文件写入（本轮新增）

这是本轮从"完全缺失的一步"补上的脚本——之前只有抓取和解析逻辑，没有任何代码把结果真正写成契约格式的文件。

| 函数 | 作用 |
|---|---|
| `write_expression_contract(built, project_root)` | 写`expression_matrix.tsv`；写之前检查`built$matrix`的行名（Ensembl ID）有没有重复，有重复直接`stop()`拒绝写入 |
| `write_sample_metadata_contract(meta, project_root, group_col, batch_col, expr_sample_ids)` | 写`sample_metadata.tsv`；`group_col`必须由调用者显式指定（"哪一列是分组"是判断题，函数不猜）；**必须**传入`expr_sample_ids`做交叉校验，两边样本ID对不上就报错列出差异，不静默继续 |
| `append_project_manifest(entry, project_root)` | 往`project_manifest.json`追加一条记录，不存在就新建；永远只追加不覆盖历史记录 |
| `package_versions(pkgs)` | 辅助函数，取一组包的版本号，方便塞进manifest entry里做复现性记录 |

### 3.7 `tests/test_bulk_geo_data_prep.R` —— 回归测试套件（本轮新增）

用`testthat`写的纯合成数据测试（不需要联网、不需要真实GSE号），跑法：
```bash
cd bulk-geo-data-prep && Rscript -e 'testthat::test_file("tests/test_bulk_geo_data_prep.R")'
```
当前26个断言全部通过，覆盖7个测试块：

1. `looks_like_raw_counts`——raw/normalized/空矩阵三种情况都要判断对（空矩阵这条是本轮崩溃bug的回归测试）
2. `build_expression_matrix`——用一个人工构造的1对多+多对1映射场景，验证折叠规则（保留总表达量最高的候选行）和丢弃计数是否正确
3. `clean_sample_names`——验证后缀清洗规则
4. `parse_characteristics`——验证宽表透视和缺失key的NA处理
5. `reconcile_clinical_ids`——验证"能唯一匹配就匹配、匹配不上就返回NULL"两种情况
6. `write_sample_metadata_contract`——验证sample_id不匹配、group_col不存在两种情况都会报错，正常情况能正确写出`sample_id/group/batch`三列
7. `write_expression_contract`——验证重复gene_id会被拒绝写入

**作用**：以后改`scripts/`下任何脚本，先跑一遍这个测试套件，能立刻抓到"又把某个边界情况改崩了"这类回归问题，不需要每次都重新用真实GSE号做端到端验证。

---

## 4. 输出契约（下游skill都按这个读）

```
project_root/
├── 00_raw/                     # 原始下载文件，留痕用
├── 01_expression_matrix/
│   ├── expression_matrix.tsv   # gene_id(Ensembl,唯一) + gene_symbol + 各样本列
│   └── sample_metadata.tsv     # sample_id/group/batch(硬契约) + 任意临床扩展列
└── project_manifest.json       # 每次运行追加一条审计记录
```

---

## 5. 已知局限 / 尚未验证的场景

目前只用**一个真实accession**（GSE52778，人类，NCBI-generated-counts路径）跑通了完整端到端流程并验证契约格式正确。以下场景代码逻辑已实现，但**尚未用真实数据验证**，按计划推后处理：

- 小鼠GSE60450（6组设计，测试复杂metadata解析）
- 人类多数据集GSE3524+GSE13601（测试多数据集合并、为`bulk-combat-correction`衔接做准备）
- Processed-only边缘case（如GSE116904，series matrix只有归一化值，要去supplementary找raw counts）
- 大鼠、果蝇物种（需要先安装`org.Rn.eg.db`、`org.Dm.eg.db`）

---

## 6. 本轮定稿过程中发现并修复的问题

用真实数据测试GSE52778时，发现并修复了5处问题：

1. **`pdata`丢失**：NCBI counts路径命中时从未取series matrix的样本元数据，最常见路径下`sample_metadata`完全拿不到
2. **空矩阵崩溃**：纯RNA-seq系列的series matrix常常是0行（提交者没往里传表达矩阵），`looks_like_raw_counts()`对此直接崩溃
3. **基因ID折叠逻辑缺失**：`map_gene_ids()`返回1对多/多对1映射后，没有任何代码把它折叠成契约要求的"每个gene_id一行"，新增`build_expression_matrix()`补上
4. **多平台静默选择**：一个GSE对应多个平台时原来只发warning就继续用第一个，改成硬性stop要求显式选择
5. **样本ID交叉校验缺失**：`expression_matrix.tsv`和`sample_metadata.tsv`之间没有校验两边样本ID是否一致，新增校验并拒绝写入不一致的情况

---

## 7. 打分（对照开发计划书第5节）

| 维度 | 权重 | 得分 | 说明 |
|---|---|---|---|
| 功能价值 | 30 | 26 | 触发场景和反例边界清晰；多数据集/物种/临床文件路径代码已实现但未用真实数据验证 |
| 稳定性 | 30 | 28 | 契约强校验、失败即报错不静默、26个断言的回归测试；仅1个真实accession端到端验证过 |
| 易操作性 | 20 | 19 | SKILL.md 168行（远低于500行上限）；报错信息清晰具体 |
| 安全性（红线） | 20 | 20 | 无eval/system/install.packages等注入风险；联网域名已声明（www/ftp.ncbi.nlm.nih.gov）；无硬编码凭证；文件操作限定在project_root内；manifest审计记录完整 |
| **总分** | | **93** | **A级** |

安全红线自查（计划书第6节）全部通过，无一票否决项。
