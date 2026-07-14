# bulk-ppi-network 详细介绍

> 状态：v1定稿（A级，92/100，见文末打分）
> 定稿日期：2026-07-14
> 对应源码：`D:\bulkrnaproject\bulk-ppi-network\`

---

## 1. 这个skill解决什么问题

拿到`bulk-deg-analysis`的显著基因列表后，除了通路层面的富集分析（`bulk-enrichment-analysis`），另一个常见问题是"这些基因在蛋白质相互作用层面是不是抱团的？哪几个基因是网络里的核心节点？"——这是`bulk-ppi-network`要回答的问题，用STRING数据库构建PPI网络，做简单的度数（degree）拓扑分析找hub基因。

这是家族里**第二个**需要联网的skill（另一个是`bulk-enrichment-analysis`的KEGG路径），也是原计划书里唯一明确点名"必须联网"的skill。它的核心难点不在算法本身（STRING/STRINGdb已经把映射和网络查询都封装好了），而在于**STRINGdb这个包本身有两个不直观的行为，不处理就会产出错误结果或直接崩溃**——这两个坑都是本轮用真实数据测试时踩到、然后修的（见第6节）。

### 什么时候会触发
- 已有`deg_results.tsv`，要做PPI网络/STRING分析
- 要找hub基因

### 什么时候不会触发（明确反例）
- DEG分析本身（`bulk-deg-analysis`的事）
- GO/KEGG通路富集（`bulk-enrichment-analysis`的事）
- 复杂的网络药理学结论（药物靶点推测等）——只报degree/hub这类拓扑统计量

---

## 2. 核心能力一览

| 能力 | 说明 |
|---|---|
| STRING交互数据去重 | `get_interactions()`会把每条无向边返回**两次**（A→B和B→A，分数相同）——不去重直接建图会让每个节点的度数被静默翻倍，`dedupe_interactions()`专门处理这个 |
| 基因-STRING ID映射的多对一去重 | 多个基因symbol（别名、历史记录）常常映射到同一个STRING蛋白ID，不处理会导致igraph建图时报"重复顶点名"错误——`dedupe_string_mapping()`按最低padj保留一个代表 |
| 孤立节点保留 | STRING没找到任何互作的基因不会被丢弃，会作为度数为0的孤立节点保留在网络里 |
| 未映射基因如实报告 | 有些基因symbol映不到STRING ID（废弃命名、STRING没有蛋白层面数据），会报出具体数量和名单，不静默丢弃 |
| 置信度阈值作为判断题 | STRING的combined score阈值（400/700/150对应中/高/低置信度）是需要向用户说明利弊的判断，不是写死的默认值 |
| 联网范围收敛 | 只用STRINGdb本身下载的静态参考数据（映射到`stringdb-downloads.org`，按物种+版本缓存一次），可视化用本地igraph画图，不调用STRINGdb自带的服务端渲染函数（`get_png()`），避免额外的联网依赖 |
| 契约留痕 | 结果表、图表落盘，`project_manifest.json`追加运行记录 |

---

## 3. 文件清单详解

```
bulk-ppi-network/
├── SKILL.md
├── references/
│   └── string-network-construction.md
├── scripts/
│   ├── build_ppi_network.R
│   └── plot_ppi_network.R
└── tests/
    └── test_bulk_ppi_network.R
```

### 3.1 `SKILL.md` —— 入口文件

包含：YAML frontmatter（`description`覆盖PPI/hub基因触发场景+反例；`compatibility`明确写出联网域名是`stringdb-downloads.org`、是一次性缓存不是每次都联网，和`bulk-enrichment-analysis`的KEGG路径形成对比）、6步workflow、输出契约、常见坑清单（5条，含两个STRINGdb行为坑）、脚本函数索引。

### 3.2 `references/string-network-construction.md` —— STRING网络构建的关键细节

核心内容：
- **联网范围说明**：实际下载域名是`stringdb-downloads.org`（不是`string-db.org`本身），三个文件（protein.aliases约19MB、protein.info约2MB、protein.links约79MB，人类物种），按(物种,版本)缓存一次；强调必须传入持久化的`input_directory`，否则每次运行都重新下载~100MB
- **`get_interactions()`双向重复边**的详细说明和后果（不去重会让度数翻倍）
- **`map()`的多对一映射反向歧义**的详细说明（本轮真实踩到，见第6节）
- 物种对照表（human=9606/mouse=10090/rat=10116/fly=7227）
- score_threshold三档的取舍说明（400默认/700高置信度/150低置信度）
- 网络规模提醒：基因数太多会产出难以阅读的"毛线团"网络，建议提醒用户收紧阈值而不是直接画一个不可读的图

### 3.3 `scripts/build_ppi_network.R` —— 核心网络构建逻辑

| 函数 | 作用 |
|---|---|
| `build_ppi_gene_set(project_root, comparison, padj_threshold, log2fc_threshold)` | 从`deg_results.tsv`筛出显著基因；额外保留`padj`/`log2FC`两列（不只是gene_id/gene_symbol），供后面的映射去重当tie-break依据 |
| `init_string_db(organism, version, score_threshold, cache_dir)` | 创建`STRINGdb`对象；`cache_dir`必须是持久化目录 |
| `dedupe_string_mapping(mapped)` | **本轮修复的关键bug所在**：把多个基因symbol映射到同一个STRING ID的情况折叠成一行，保留padj最低（最显著）的那个候选——和`bulk-geo-data-prep`的`build_expression_matrix()`、`bulk-enrichment-analysis`的`collapse_entrez_map_by_rank()`是同一条家族设计原则的第三次应用：歧义映射永远挑一个最强代表，不做平均/加总 |
| `map_genes_to_string(string_db, gene_set)` | 调用`string_db$map()`后内部自动跑`dedupe_string_mapping()`；返回值带`n_unmapped`/`unmapped_symbols`属性，调用方必须把这两个报给用户 |
| `get_ppi_interactions(string_db, mapped)` | 拉取交互数据，故意不在这里去重（把去重逻辑单独放`dedupe_interactions()`，便于独立测试） |
| `dedupe_interactions(interactions)` | **另一个本轮验证的关键点**：把STRING返回的A→B/B→A双向重复边折叠成一条无向边 |
| `build_ppi_graph(interactions, mapped)` | 用去重后的交互数据建`igraph`对象，孤立的映射基因也会作为0度顶点保留；把`combined_score`整列传给`graph_from_data_frame()`让它自动挂载成边属性，不用手动按顺序匹配 |
| `compute_network_topology(g, mapped, top_n)` | 计算每个节点的度数，度数最高的前N个（默认10）标记为hub候选；度数为0的节点不会被标记为hub |
| `write_ppi_contract(g, node_topology, mapped, project_root, comparison)` | 写`ppi_edges_{comparison}.tsv`和`ppi_nodes_{comparison}.tsv` |
| `append_ppi_manifest(entry, project_root)` | 追加`project_manifest.json`记录 |

### 3.4 `scripts/plot_ppi_network.R` —— 可视化

`plot_ppi_network(g, node_topology, out_path, label_hubs_only)`：用本地`igraph::plot()`画网络图（Fruchterman-Reingold布局），hub节点标红加大、只给hub节点加文字标签（避免非hub节点的标签把图挤爆），边的粗细按`combined_score`映射。写PNG文件。

### 3.5 `tests/test_bulk_ppi_network.R` —— 回归测试套件

用`testthat`写的纯合成数据测试（不需要联网、不需要真实STRING API调用），跑法：
```bash
cd bulk-ppi-network && Rscript -e 'testthat::test_file("tests/test_bulk_ppi_network.R")'
```
当前16个断言全部通过，覆盖：
- `dedupe_interactions()`——双向重复边正确折叠成一条，含0行输入的边界情况
- `dedupe_string_mapping()`——多对一映射按最低padj正确保留代表
- `build_ppi_graph()`——**专项回归测试**：同时构造"多对一映射"+"双向重复边"两种情况，验证建图不报错、孤立节点保留、边数正确折叠
- `compute_network_topology()`——度数计算和hub标记正确，孤立节点不会被标记为hub
- `write_ppi_contract()`——写出的两个契约文件列名和行数符合预期

真实的STRINGdb映射/交互查询（需要联网）已经用GSE52778真实DEG结果验证过，见第5节。

---

## 4. 输出契约

```
project_root/
├── 03_deg_results/deg_results.tsv        # 输入来源
├── 06_ppi_network/
│   ├── ppi_edges_{comparison}.tsv        # string_id_a/b, gene_symbol_a/b, combined_score
│   ├── ppi_nodes_{comparison}.tsv        # gene_id, gene_symbol, string_id, degree, is_hub
│   └── network_plot_{comparison}.png
└── project_manifest.json
```

目前家族里没有下游skill会程序化读取PPI网络结果，表结构没有强制自定义schema，但仍然要求落盘而不是只在对话里展示。

---

## 5. 真实数据验证结果

用`bulk-deg-analysis`真实产出的GSE52778 `Dexamethasone_vs_Untreated`比较结果做了端到端验证（用比默认更严格的阈值 `padj<0.01, |log2FC|>=1.5` 筛出165个显著基因，避免默认阈值下2110个基因产出不可读的网络）：

- **基因映射**：165个基因里151个映射成功，14个未映射（多是`LINC*`/`*-AS1`等非编码RNA，STRING没有对应蛋白记录——符合预期，未映射列表也如实打印了出来）
- **去重前后对比**：STRING返回190条原始交互记录，去重后95条——**正好是一半**，直接验证了"双向重复边"这个行为确实存在且去重逻辑正确
- **网络结构**：147个节点（151映射基因去重到147，去掉了4个因多对一映射被折叠的重复STRING ID）、95条边
- **Hub基因结果的生物学合理性**：排名靠前的hub基因包括`TSC22D3`（即GILZ，糖皮质激素诱导的经典标志基因）和`FOXO1`（糖皮质激素信号通路的关键下游转录因子）——对地塞米松处理这个实验设计来说，这两个基因出现在hub列表里是非常直接的阳性对照信号
- **网络图**：人工检查过PNG，hub节点标红聚集在图的一侧，孤立节点分布在外围，布局清晰可读

**已知局限**：
- 只验证了人类（human/9606）物种；小鼠/大鼠/果蝇的STRING物种代码是照官方文档配置的，未实测
- 只测试了一个score_threshold（400，默认值），700/150两档未做真实数据对比

---

## 6. 本轮定稿过程中发现并修复的问题

用GSE52778真实数据测试时，发现并修复了2个真实bug：

1. **STRINGdb返回双向重复边**：第一次调用`get_interactions()`时发现6个基因只应该有3条边左右的交互，实际返回了2条看起来重复的记录（A→B和B→A分数相同）。如果直接用这份原始数据建`igraph`，每个节点的度数会被静默算成两倍——这种错误不会报错，只会让所有hub基因的度数看起来虚高一倍。修复：新增`dedupe_interactions()`，按排序后的顶点对+去重的方式折叠成一条无向边，在165基因的真实测试里验证了"190条原始记录→95条去重后记录，正好减半"，坐实了这个行为。

2. **基因symbol到STRING ID的多对一映射未处理**：用165个基因跑真实映射时，`graph_from_data_frame()`直接报错"vertices contains duplicated vertex names"——排查后发现是多个基因symbol（比如同一个基因的不同别名）映射到了同一个STRING蛋白ID，导致传给igraph的顶点名单里有重复。这是和`bulk-geo-data-prep`的`build_expression_matrix()`、`bulk-enrichment-analysis`的`collapse_entrez_map_by_rank()`同一类"多对一映射歧义"问题的第三次出现——已经是这个家族里反复验证过的一条通用设计原则。修复：新增`dedupe_string_mapping()`，按最低padj（不是表达量，因为这一步已经没有表达量信息，padj是最接近的"哪个候选更可靠"的替代指标）保留一个代表，让`map_genes_to_string()`内部自动调用这个折叠逻辑。

两个bug都不是理论推测——都是拿真实GSE52778数据跑通整个流程时实际触发、观察到错误信息、再定位修复的，修复后都补了不需要联网的单元测试专项覆盖，防止未来改动时回归。

---

## 7. 打分（对照开发计划书第5节）

| 维度 | 权重 | 得分 | 说明 |
|---|---|---|---|
| 功能价值 | 30 | 26 | 触发场景和反例边界清晰；用真实数据端到端验证过，hub基因结果生物学上合理（TSC22D3/FOXO1都是糖皮质激素响应的经典基因）；多物种/多阈值组合尚未用真实数据测试 |
| 稳定性 | 30 | 27 | 两个STRINGdb行为坑（双向重复边、多对一映射）都是真实数据测试中发现并修复的，不是理论推测；16个断言的回归测试专项覆盖了这两个坑；契约校验（未映射基因如实报告、孤立节点保留）设计到位 |
| 易操作性 | 20 | 19 | SKILL.md 125行左右，远低于500行上限；报错信息具体（未映射基因列表、找不到comparison时列出可用选项等） |
| 安全性（红线） | 20 | 20 | 无eval/system/install.packages等注入风险；联网域名`stringdb-downloads.org`如实披露、且明确是一次性缓存而非每次调用；无硬编码凭证；文件操作限定在project_root内；manifest审计记录完整；刻意避开STRINGdb的服务端渲染函数以收窄联网面 |
| **总分** | | **92** | **A级** |

安全红线自查（计划书第6节）全部通过，无一票否决项。
