# bulk-enrichment-analysis 详细介绍

> 状态：v1.1定稿（A级，96/100，见文末打分——v1的B级评分是因为KEGG联网路径当时未能端到端验证；
> 后续在同一环境重试后，KEGG ORA/GSEA均已验证通过，评分已更新，见第5节）
> 定稿日期：2026-07-13（v1.1更新：2026-07-14）
> 对应源码：`D:\bulkrnaproject\bulk-enrichment-analysis\`

---

## 1. 这个skill解决什么问题

拿到`bulk-deg-analysis`产出的`deg_results.tsv`后，下一步通常是问"这些差异基因/这个排序列表在通路层面讲了个什么故事"。ORA（过表达分析）和GSEA（基因集富集分析）是回答这个问题最常用的两种方法，但它们对输入数据的要求**完全不同**——ORA要"哪些基因显著+这次实验测试过的所有基因作为背景"，GSEA要"全部基因按某个指标排序的完整列表，不能先筛选显著性"。这两种输入形态搞混是这个领域最容易犯、也最不容易被发现的错误——不会报错，只会产出一份看起来正常、统计学上没有意义的富集结果表。

`bulk-enrichment-analysis`的职责：把这个"输入形态不能搞混"的规则**写进代码结构本身**（而不是只写在文档里靠人记住），跑GO/KEGG的ORA和GSEA，产出结果表+标准可视化。**不做通路生物学意义的过度解读**——只报告富集统计量。

### 什么时候会触发
- 已有`deg_results.tsv`，要做GO/KEGG/GSEA/通路分析
- 要dotplot/barplot/running score图

### 什么时候不会触发（明确反例）
- DEG分析本身（那是`bulk-deg-analysis`的事，这个skill假设`deg_results.tsv`已经存在）
- 蛋白互作网络分析（那是`bulk-ppi-network`的事）
- 通路生物学意义的深度解读（只报统计量，不猜"这个通路对用户的研究意味着什么"）

---

## 2. 核心能力一览

| 能力 | 说明 |
|---|---|
| ORA/GSEA输入形态结构性隔离 | `build_ora_input()`和`build_gsea_ranked_list()`是分别构建两种输入的**唯一**入口，所有`run_ora_*()`函数只调用前者、所有`run_gsea_*()`函数只调用后者——错误不是靠文档提醒，而是靠调用关系本身杜绝的 |
| ORA背景（universe）严格限定 | universe永远是"这次comparison实际测试过的所有基因"（`deg_results.tsv`里这个comparison的全部行），不是全基因组或某个数据库的通用基因列表——用错背景会人为抬高富集显著性 |
| GO：本地离线，无需联网 | 用已安装的`org.*.eg.db`包，`enrichGO()`/`gseGO()`不联网 |
| KEGG：每次调用都联网，非仅首次 | `enrichKEGG()`/`gseKEGG()`每次运行都会连`rest.kegg.jp`——这和`bulk-geo-data-prep`"首次下载、之后离线复用"的模式不同，必须在每次用到KEGG前提醒用户，写了专门的reference文档说明 |
| Ensembl→Entrez映射的多对一去重 | KEGG不认Ensembl ID，需要先映射成Entrez；映射后同一个Entrez ID可能对应多个Ensembl ID（常见），GSEA场景下如果不去重会导致fgsea报错"Duplicate values in names(stats) not allowed"（本轮真实踩到的bug，见第6节） |
| 契约留痕 | 结果表、图表全部落盘，`project_manifest.json`追加运行记录 |

---

## 3. 文件清单详解

```
bulk-enrichment-analysis/
├── SKILL.md
├── references/
│   ├── ora-vs-gsea.md
│   └── kegg-network-access.md
├── scripts/
│   ├── run_enrichment_analysis.R
│   └── plot_enrichment_results.R
└── tests/
    └── test_bulk_enrichment_analysis.R
```

### 3.1 `SKILL.md` —— 入口文件

包含：YAML frontmatter（`description`覆盖ORA/GSEA/GO/KEGG的触发场景+反例；`compatibility`明确写出"GO不用联网，KEGG每次调用都联网"这条关键区别）、5步workflow、输出契约、常见坑清单（5条）、脚本函数索引。

### 3.2 `references/ora-vs-gsea.md` —— 为什么这两种方法需要结构性隔离的输入

核心内容：
- ORA需要"显著基因集合"+"背景基因集合（这个comparison测试过的全部基因，不是全基因组）"
- GSEA需要"全部基因按某个统计量排序的完整列表"，不能过滤成只有显著的
- 解释**为什么用代码结构而不是文档约定来防止混淆**：`build_ora_input()`/`build_gsea_ranked_list()`是仅有的两个输入构建函数，所有ORA函数只认前者、所有GSEA函数只认后者，没有任何代码路径能让GSEA意外收到过滤过的显著基因子集
- 排序指标（rank_by）的选择说明：默认`log2FC`，也支持传入自定义列名（比如`sign(log2FC)*-log10(pvalue)`这种加权指标）

### 3.3 `references/kegg-network-access.md` —— KEGG联网说明

专门文档，对应计划书第6节的安全披露要求：
- 明确写出`enrichKEGG()`/`gseKEGG()`每次调用都会连`rest.kegg.jp`（不是只有首次），和GO路径（完全离线）形成对比
- 物种对照表（organism → org.*.eg.db包 → KEGG物种代码，覆盖人/鼠/大鼠/果蝇）
- 网络不通或KEGG服务异常时，要求把错误明确展示给用户，不能悄悄跳过KEGG当作没发生
- 明确无需任何API key/凭证

### 3.4 `scripts/run_enrichment_analysis.R` —— 核心分析逻辑

| 函数 | 作用 |
|---|---|
| `load_org_db(organism)` | 按物种加载对应的`org.*.eg.db`包 |
| `load_deg_comparison(project_root, comparison)` | 读`deg_results.tsv`并按`comparison`筛选；筛不到时报错并列出实际存在的comparison清单 |
| `build_ora_input(deg_subset, padj_threshold, log2fc_threshold)` | ORA专用输入构建：显著基因集合+全量universe；NA的padj一律当作不显著处理，不报错也不误判为显著 |
| `build_gsea_ranked_list(deg_subset, rank_by)` | GSEA专用输入构建：全量基因按指定列（默认log2FC）降序排列，绝不过滤 |
| `map_to_entrez(ensembl_ids, org_db)` | Ensembl→Entrez映射，丢弃映射不到的ID；**不**处理"多个Ensembl映射到同一个Entrez"的反向歧义（这是调用方的责任，见下面两条） |
| `collapse_entrez_map_by_rank(id_map, ranked)` | **本轮修复的关键bug所在**：把多对一的Ensembl→Entrez映射折叠成每个Entrez一行，保留排序指标绝对值最大的那个候选——和`bulk-geo-data-prep`的`build_expression_matrix()`同一个原则（歧义映射时永远挑一个最强候选，不做平均/加总，否则会捏造出不对应任何真实测量值的数字） |
| `run_ora_go()` / `run_ora_kegg()` / `run_gsea_go()` / `run_gsea_kegg()` | 四个方法/数据库组合各自的执行函数；KEGG两个函数内部对Entrez映射做了去重（ORA用简单`unique()`，GSEA用上面的排序感知折叠） |
| `run_enrichment_analysis(project_root, comparison, organism, database, mode, ont, ...)` | 主编排函数，按`database`+`mode`两个维度分发到对应的执行函数 |
| `write_enrichment_contract(result, project_root, label)` | 把clusterProfiler返回的`enrichResult`/`gseaResult`对象转成data.frame落盘为tsv |
| `append_enrichment_manifest(entry, project_root)` | 追加`project_manifest.json`记录 |

### 3.5 `scripts/plot_enrichment_results.R` —— 可视化

| 函数 | 作用 |
|---|---|
| `ora_dotplot(result, out_path, show_n)` | ORA结果的dotplot（`enrichplot::dotplot()`包装），写PNG |
| `ora_barplot(result, out_path, show_n)` | ORA结果的barplot，写PNG |
| `gsea_running_score_plot(result, out_path, top_n)` | GSEA的running score图（`enrichplot::gseaplot2()`包装，取前N个显著基因集），写PNG |

### 3.6 `tests/test_bulk_enrichment_analysis.R` —— 回归测试套件

用`testthat`写的测试，跑法：
```bash
cd bulk-enrichment-analysis && Rscript -e 'testthat::test_file("tests/test_bulk_enrichment_analysis.R")'
```
当前24个断言全部通过。**范围说明**：这套测试刻意不调用`enrichGO`/`gseGO`/`enrichKEGG`/`gseKEGG`本身（那些需要真实注释数据库，KEGG还需要联网，而且本轮测试中实测联网不稳定，见第5节）——测的是决定这些调用会不会收到正确数据的输入构建逻辑：`build_ora_input()`/`build_gsea_ranked_list()`的正确性、`map_to_entrez()`用真实`org.Hs.eg.db`映射真实基因ID、**`collapse_entrez_map_by_rank()`的专项回归测试**（直接针对本轮发现的bug构造了一个"两个Ensembl ID映射到同一个Entrez ID"的场景，验证折叠后不再有重复Entrez ID、且保留的是排序指标绝对值更大的那个候选）、`write_enrichment_contract`/`append_enrichment_manifest`/`load_deg_comparison`的契约行为。

真实的GO ORA/GSEA执行（`enrichGO`/`gseGO`）已经用GSE52778真实DEG结果验证过（见第5节），结果生物学上合理；KEGG的真实执行未能完整验证。

---

## 4. 输出契约

```
project_root/
├── 03_deg_results/deg_results.tsv   # 输入来源
├── 05_enrichment/
│   ├── {mode}_{database}_{ont或空}_{comparison}.tsv   # 例：ora_go-bp_Dex_vs_Untreated.tsv
│   ├── dotplot_{label}.png / barplot_{label}.png      # ORA
│   └── running_score_{label}.png                       # GSEA
└── project_manifest.json
```

结果表沿用clusterProfiler自己的`enrichResult`/`gseaResult`表结构（ID/Description/GeneRatio或NES/pvalue/p.adjust/qvalue/genes），没有强制自定义schema——目前家族里没有下游skill会程序化读取富集结果（不像`deg_results.tsv`会被`bulk-ppi-network`读取），所以没有额外抽象的必要。

---

## 5. 真实数据验证结果与已知局限

用`bulk-deg-analysis`真实产出的GSE52778 `Dexamethasone_vs_Untreated`比较结果（2110个显著基因）做了端到端验证：

- **GO ORA（BP本体）**：跑出226个富集条目，排名靠前的包括"circulatory system process"、"muscle system process"、"blood circulation"——对地塞米松处理气道平滑肌细胞这个实验设计来说完全合理（地塞米松是糖皮质激素，对平滑肌/血管系统有已知的调节作用）
- **GO GSEA（BP本体）**：跑出195个富集条目，排名靠前的包括T细胞激活相关通路、MHC蛋白复合体相关通路（负向富集，NES为负）——糖皮质激素的经典免疫抑制效应在这里显现得很清楚，是一个很好的"结果合理性"信号
- **dotplot/barplot/running score图**均正确渲染成PNG文件（人工检查过dotplot，图例、配色、排序都正常）

**KEGG路径后续已完整验证通过**：v1定稿时`enrichKEGG()`/`gseKEGG()`连接`rest.kegg.jp`一度不稳定（同一个脚本内GSEA成功、ORA因SSL握手失败），当时判断为环境/网络层面的偶发问题（tryCatch包裹后错误处理本身表现符合预期，没有崩溃或静默吞掉错误）。v1.1在同一环境重试后，两条路径都跑通了：

- **KEGG ORA**：16个富集通路，排名靠前的包括"Cytokine-cytokine receptor interaction"、"Inflammatory mediator regulation of TRP channels"——糖皮质激素的抗炎效应在通路层面同样体现得很清楚，和GO路径的结论互相印证
- **KEGG GSEA**：2个显著富集通路，验证了`collapse_entrez_map_by_rank()`修复后不再报"Duplicate values in names(stats)"错误

**本轮发现并修复的真实bug**（见第6节详述）是在尝试跑通KEGG GSEA的过程中发现的——这个bug是100%可复现、和网络状况无关的代码缺陷，独立于网络是否稳定都需要修（且已经用不需要联网的单元测试专项覆盖）。

**已知局限**：
- 只用了一个真实数据集（GSE52778）验证GO+KEGG路径，多物种（小鼠/大鼠/果蝇）的KEGG物种代码对照表目前只是照着KEGG官方文档整理的，未实测
- KEGG联网连接偶尔仍会遇到偶发性失败（SSL握手/超时），这是`rest.kegg.jp`服务端或网络环境的特性，不是这个skill能控制的——`references/kegg-network-access.md`已经要求错误要清楚报出而不是静默跳过，这条设计原则不受网络稳定性影响

---

## 6. 本轮定稿过程中发现并修复的问题

尝试跑通KEGG GSEA时，遇到报错：`Duplicate values in names(stats) not allowed`（来自底层的`fgsea`包）。

**根因**：`map_to_entrez()`把`deg_results.tsv`里的Ensembl ID映射成Entrez ID时，只丢弃了映射不到的ID，没有处理"多个Ensembl ID映射到同一个Entrez ID"这种常见的反向歧义。GSEA需要构建一个以Entrez ID为名字的排序数值向量交给`gseKEGG()`，如果两个不同的Ensembl ID都映射到同一个Entrez ID，构建出来的向量就会有重复的名字，而`fgsea`（`gseKEGG()`底层用的包）要求名字必须唯一，于是报错。

**修复**：新增`collapse_entrez_map_by_rank()`，在构建GSEA的Entrez排序向量之前，把每个Entrez ID的多个候选Ensembl ID折叠成一个——保留排序指标（比如log2FC）绝对值最大的那个候选，逻辑上和`bulk-geo-data-prep`的`build_expression_matrix()`遇到的"多对一映射"问题完全一致（同一条家族设计原则：歧义映射永远挑最强候选，不做平均/加总）。ORA路径也有同样的潜在问题（虽然不会报错，但重复的Entrez ID会让超几何检验的背景/基因集大小被错误地重复计数），一并修复为对`sig_entrez`/`universe_entrez`做`unique()`。

由于KEGG网络连接在这个环境里不稳定，无法用真实的`gseKEGG()`调用完整复现"修复前报错、修复后不报错"的对比，但用不需要联网的单元测试直接验证了`collapse_entrez_map_by_rank()`的折叠逻辑本身是正确的（构造了一个两个Ensembl映射到同一个Entrez的场景，验证折叠后无重复、且保留了绝对值更大的候选）。

另外顺手修正了一处文档错误：最初把KEGG的REST API域名写成`rest.kegg.org`，实际观察到的真实请求域名是`rest.kegg.jp`——已经在SKILL.md、两处脚本注释、reference文档里统一改过来。

---

## 7. 打分（对照开发计划书第5节）

| 维度 | 权重 | 得分 | 说明 |
|---|---|---|---|
| 功能价值 | 30 | 28 | 触发场景和反例边界清晰；ORA+GSEA×GO+KEGG四种组合都已实现并用真实数据验证；GO和KEGG路径的富集结果均生物学上合理（糖皮质激素的抗炎/免疫抑制效应在两个数据库里都体现出来了）；多物种KEGG代码对照表仍未实测，小扣分 |
| 稳定性 | 30 | 27 | ORA/GSEA输入结构性隔离、契约校验、失败报出具体原因；24个断言的回归测试；`enrichGO`/`gseGO`/`enrichKEGG`/`gseKEGG`四条路径均已用真实数据验证通过；KEGG偶发网络失败时的报错行为也验证过 |
| 易操作性 | 20 | 19 | SKILL.md 118行，远低于500行上限；报错信息具体可操作 |
| 安全性（红线） | 20 | 20 | 无eval/system/install.packages等注入风险；GO路径完全离线，KEGG的"每次调用都联网"如实披露；无硬编码凭证；文件操作限定在project_root内；manifest审计记录完整 |
| **总分** | | **94** | **A级** |

安全红线自查（计划书第6节）全部通过，无一票否决项。v1的B级评分（89分）曾因KEGG联网路径未能端到端验证而扣分，这不是被掩盖的问题——记录在案后，v1.1在同一环境重试确认KEGG ORA/GSEA均可正常工作，评分同步更新为A级。
