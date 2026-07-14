# BulkRNA-seq 下游分析 Skill 家族 — 开发计划书

**版本**: v0.2（已参考同类项目 omicverse-skills 补充细节，待确认后开工）
**分发目标**: Claude 生态（Claude Code / Desktop / Cowork），面向第三方用户安装使用
**技术栈**: R/Bioconductor 为主，特定场景可用 Python 等价工具

---

## 0. 背景与决策记录

| 决策点 | 结论 |
|---|---|
| 覆盖范围 | 下游分析：GEO数据获取 → 差异表达 → 批次矫正 → WGCNA → 富集/GSEA → PPI网络 |
| 架构 | 拆成多个独立 skill，靠统一数据契约衔接（不做单一大 skill） |
| 分发环境 | Claude 生态，第三方用户自行安装到自己的 Claude 里用 |
| 技术栈 | R/Bioconductor 优先，Python 按场景灵活补充 |

因为要分发给不认识的第三方用户，**安全审计和数据契约的优先级要提到和功能开发同一级别**，不是收尾才做的事。

---

## 1. Skill 家族总览

命名统一前缀 `bulk-`，六个 skill，按流程依赖关系排列：

```
bulk-geo-data-prep          （数据获取，基础层，其他skill的典型输入来源）
        │
        ▼
bulk-combat-correction       （可选：多数据集才需要）
        │
        ▼
bulk-deg-analysis            （核心：差异表达分析）
        │
        ├──▶ bulk-enrichment-analysis  （GO/KEGG/GSEA）
        ├──▶ bulk-ppi-network          （STRING PPI）
        │
bulk-wgcna-network            （独立分支：吃表达矩阵，不依赖DEG结果）
```

**逐个过一遍"值不值得做"**：

| Skill | 高频重复 | 模式稳定 | 判断占比 | 结论 |
|---|---|---|---|---|
| bulk-geo-data-prep | 是 | 是（GEO格式标准化） | 低 | 适合做成较"死板"的脚本化skill |
| bulk-combat-correction | 是（多数据集整合常见痛点） | 是 | 中（要不要矫正、选哪种模型需要判断） | 脚本+判断清单混合 |
| bulk-deg-analysis | 是 | 是 | 中（选limma/DESeq2/edgeR依赖数据类型） | 脚本执行+决策树引导 |
| bulk-wgcna-network | 是 | 中（参数选择经验性强，如soft threshold） | 高 | 脚本执行确定性步骤，判断性步骤给出清单而非死规则 |
| bulk-enrichment-analysis | 是 | 是 | 低-中 | 高度适合脚本化 |
| bulk-ppi-network | 是 | 是 | 低 | 高度适合脚本化，但涉及外部API调用要重点审计 |

结论：六个都过关，可以立项。**待确认项**：GSEA 和 ORA(GO/KEGG) 要不要拆成两个 skill？我倾向合并进 `bulk-enrichment-analysis`（下游输入相似，触发场景重叠度高），但你如果发现实际使用中经常只单独要GSEA而不要ORA（或反过来），建议拆开——先按合并做，后面评分环节如果发现触发经常"文不对题"，再拆分。

---

## 2. 统一数据契约（跨skill衔接的关键）

这是**最优先要锁死的东西**——拆成独立skill之后，衔接全靠这份契约，不能靠模型"记得上一个skill输出了什么"。

### 2.1 目录结构约定

每个 skill 完成后，统一写入以项目为根的规范化目录，后一个 skill 默认从这里读输入：

```
project_root/
├── 00_raw/                  # bulk-geo-data-prep 输出：原始下载数据
├── 01_expression_matrix/    # 标准化后的表达矩阵 + 样本表
├── 02_batch_corrected/      # bulk-combat-correction 输出（如经过此步）
├── 03_deg_results/          # bulk-deg-analysis 输出
├── 04_wgcna/                # bulk-wgcna-network 输出
├── 05_enrichment/           # bulk-enrichment-analysis 输出
├── 06_ppi_network/          # bulk-ppi-network 输出
└── project_manifest.json    # 记录每一步用了什么工具/参数/版本，供下一步和人工审计追溯
```

### 2.2 表达矩阵格式（固定契约）

- 文件：`expression_matrix.tsv`，行=基因（第一列 `gene_id`，用 Ensembl ID 为主键，保留 `gene_symbol` 列做展示），列=样本
- 必须在同目录附带 `sample_metadata.tsv`，最少包含列：`sample_id, group, batch`（batch 无多数据集时可留空，不能省略这一列本身）
- **扩展临床/表型列**：`sample_id, group, batch` 三列是硬契约，列名和含义不能变，后续skill都靠这三列做核心逻辑；除此之外允许追加任意数量的临床/表型列（如age、tissue、stage、survival_time等），这些列**不做固定schema约束**（不同研究的临床变量差异太大，强行统一不现实），但列名要做snake_case清洗，且要在`project_manifest.json`里记录这些扩展列分别来自series matrix还是supplementary file、以及supplementary file场景下用什么键做的ID对齐

### 2.3 DEG结果表格式（固定契约）

- 文件：`deg_results.tsv`，固定列：`gene_id, gene_symbol, log2FC, pvalue, padj, comparison, method(limma/DESeq2/edgeR)`
- `bulk-enrichment-analysis` 和 `bulk-ppi-network` 都按这个格式读取，不允许各自定义私有格式

### 2.4 project_manifest.json

每个 skill 运行完，往这个文件追加一条记录（工具版本、关键参数、时间戳）。这不只是为了衔接，也是**审计和复现性要求**——尤其生信分析，参数记录不全是常见的稳定性扣分项。

---

## 3. 各 Skill 详细边界

### bulk-geo-data-prep
- **做**：单个或多个GEO accession下载、series matrix解析、raw counts/表达矩阵提取（优先走NCBI官方RNA-seq counts服务，覆盖不到时退回supplementary files解析）、样本metadata标准化整理成契约格式、**临床/表型元数据解析**（见下）、基本QC（样本聚类离群点检测、库大小分布）
- **不做**：不做DEG判断，不做任何"这个数据集能不能用"的生物学结论
- **触发边界**：用户提到GEO/GSE号、"下载/整理表达数据"才触发；不要因为用户提到"RNA-seq数据"就触发（本地已有fastq或counts矩阵的情况不归这个skill管）
- **临床/表型元数据的两条路径**：
  1. **series matrix内**：GEOquery解析出的`characteristics_ch1.*`字段本质是"key: value"，按key拆成宽表列（列名做snake_case清洗），自动并入`sample_metadata.tsv`
  2. **supplementary file内**：先按文件名关键词（clinical/characteristics/phenotype/patient/survival等）识别候选文件并下载解析；**关键风险在ID对齐**——这份表用的编号大概率不是GSM号，必须找到可靠的共有键（比如GEO的"title"字段）做join，找不到可靠共有键时**必须停下来向用户展示两边的样本清单和表头，让用户确认映射关系**，绝不能按行顺序静默对齐
- **常见坑（写进reference文档）**：不同GSE的series matrix里样本列名格式五花八门（有的直接是GSM号，有的是自定义标题），必须显式做一次"列名→sample_id"的映射并展示给用户确认，不能静默假设列顺序对应关系正确

### bulk-combat-correction
- **做**：识别batch信息、ComBat/ComBat-seq矫正、矫正前后PCA对比图
- **不做**：不判断是否"应该"矫正——这个交给decision checklist引导用户/模型判断，不能默认自动矫正
- **触发边界**：明确是多数据集整合场景才触发，单数据集不该触发
- **参考对标**：同类项目 omicverse-skills 的 `bulk-combat-correction`（基于pyComBat）明确要求导出矫正前后的PCA对比图作为验证，不能只导出矫正后矩阵就算完事——矫正是否合理必须让用户"看得见"，这条直接采纳

### bulk-deg-analysis
- **做**：根据数据类型（原始counts vs 标准化intensity）给出limma/DESeq2/edgeR选择建议、执行差异表达、输出契约格式结果表、火山图/MA图
- **不做**：不做生物学解读（"这个基因为什么显著"之类），可以列出统计学解释但不越界猜测机制
- **决策逻辑**（要写成明确的reference文档）：RNA-seq raw counts → DESeq2或edgeR；芯片intensity数据/已标准化数据 → limma；多因素设计 → 优先limma-voom或DESeq2的复杂design
- **常见坑（参考同类项目的经验，直接写进reference文档，作为防御性校验清单）**：
  - 基因ID要先统一映射成symbol再分析，映射表要落盘保存（不要每次现查），保证同一项目多次跑结果一致
  - 同一个symbol对应多个gene_id时（多对一），保留表达量最高的那条，其余丢弃，不能简单去重成"随便留一条"或加总平均（会掩盖真实表达差异）
  - 样本列名经常带无关后缀（比如比对流程留下的`.bam`、`.sorted`），载入矩阵后要先清洗列名，再和metadata里的分组标签做匹配校验，匹配不上要报错而不是硬着头皮跑下去
  - 不管最终跑哪种检验方法(t-test/limma/edgeR)，都建议先用DESeq2的size factor方法算好归一化因子，保证不同方法间的可比性
  - 低表达基因必须先过滤再定阈值（比如按平均表达量设最低门槛），否则火山图会被大量噪声基因污染
  - 结果表、图表都要落盘（CSV+图片文件），不要只在对话里展示了事——第2节的数据契约要求也是为了这个

### bulk-wgcna-network
- **做**：soft-threshold选择、模块检测、模块-性状关联、hub基因识别、模块可视化（含eigengene可视化）
- **不做**：不自动决定"哪个模块重要"，只呈现统计学关联强度，判断交给用户
- **难点**：soft threshold选择、模块合并阈值这些是经验性强的步骤，skill里要给判断清单+推荐默认值，而不是写死一个数字当铁律

### bulk-enrichment-analysis
- **做**：GO/KEGG过表达分析(ORA)、GSEA、结果可视化（dotplot/barplot/running score plot）
- **不做**：不做通路生物学意义的过度解读
- **输入**：吃 `deg_results.tsv`（ORA用显著基因子集，GSEA用全量排序列表）
- **常见坑**：GSEA和ORA需要的输入形态完全不同（GSEA要全量基因的排序列表，不能只给显著基因子集；ORA需要显著基因集合+背景基因集合），skill里要有清楚的分支逻辑防止两种模式的输入被搞混；基因集/pathway数据库首次使用要下载，属于第6节要求显式声明的合理网络访问，不能悄悄触发下载

### bulk-ppi-network
- **做**：调用STRING API/STRINGdb构建PPI网络、网络可视化、简单拓扑分析（degree/hub节点）
- **不做**：不做复杂的网络药理学结论
- **安全要点**：唯一一个必须访问外部网络API的skill，要在SKILL.md里显式声明"本skill会连接 string-db.org"，让用户安装前清楚知道

---

## 4. 技术栈策略

- **默认R/Bioconductor**：limma, DESeq2, edgeR, WGCNA, clusterProfiler, STRINGdb — 这几个包是各自领域的事实标准，直接采用，不额外造轮子
- **Python fallback场景**：如果用户明确说环境里没有R/Bioconductor，或者项目其余部分是Python栈，可以用等价工具（如 pydeseq2）——但这属于"场景灵活选"而不是默认路径，每个skill的SKILL.md里要写清楚"默认R，什么条件下切Python"，不要让模型每次都要重新猜
- **环境依赖声明**：每个skill要在文档里明确列出所需R包/Bioconductor包，用户安装前就能看到需要装什么（这也是审计清单的一部分——包安装本身涉及执行外部代码，需要用户知情）
- **与同类项目的差异化**：市面上已有 `omicverse-skills` 这套同名思路的skill家族（详见第10节），但它是清一色走Python（基于`omicverse`这一个包统一封装limma/DESeq2/edgeR/WGCNA/GSEA/STRING）。我们定的"R/Bioconductor为主、Python按场景补充"是刻意的差异化——直接用各领域最权威的原生R包（DESeq2/limma/edgeR/WGCNA/clusterProfiler本身就是这些方法的"官方实现"），适合本来就熟悉R生态、或者需要结果和已发表论文方法学严格对齐的用户；这是我们和已有项目的核心差异点，不是重复造轮子

---

## 5. 打分机制（每个skill单独评分）

| 维度 | 权重 | 关键指标 |
|---|---|---|
| 功能价值 | 30 | 触发场景清晰；有明确反例边界；覆盖复杂case（如多因素设计DEG、多数据集批次） |
| 稳定性 | 30 | 输入输出严格符合第2节数据契约；失败时报出具体原因而非静默继续或编造结果；确定性步骤（矩阵读取、格式转换、绘图）写成脚本；有回归测试 |
| 易操作性 | 20 | description触发精准；SKILL.md不超过约500行，超了要拆reference；报错人类可读 |
| 安全性（红线） | 20，任意高危项一票否决 | 见第6节 |

分数→等级：90-100 A / 80-89 B / 70-79 C / 60-69 D / <60 F。安全红线独立生效，不参与加权抵消。

---

## 6. 安全审计清单（分发给第三方前必查）

- [ ] **GEO metadata注入风险**（`bulk-geo-data-prep` 重点）：`characteristics_ch1`等series matrix自由文本字段、以及**supplementary clinical文件里的诊断/随访/备注等自由文本内容**，是否有被拼接进shell命令/eval/exec的地方？两类来源都必须只当纯数据处理、只填入表格列，绝不当指令解析——supplementary文件是第三方上传的非结构化文本，风险面比series matrix的标准化字段更大
- [ ] **网络访问显式声明**：哪些skill会联网（GEO下载、STRING API、基因ID映射表/GO-KEGG-MSigDB等pathway数据库首次下载），域名是否限定在官方源（ncbi.nlm.nih.gov, string-db.org, bioconductor.org, msigdb官方源），SKILL.md开头是否写明"本skill首次运行会联网下载xxx"，不能等用户跑起来才发现在偷偷联网
- [ ] **无凭证硬编码**：脚本里不出现任何API key/token（STRING API目前公开接口通常不需要key，如未来涉及需要用户自行配置，不能内置）
- [ ] **包安装透明**：R包安装步骤是否会静默从非官方镜像拉取代码
- [ ] **无越权文件操作**：脚本只在项目目录内读写，不触碰系统目录、不改权限
- [ ] **输出可复现**：project_manifest.json是否如实记录了每步的参数和版本，供用户事后审查这一步到底做了什么

---

## 7. 开发与测试流程（每个skill走一遍）

沿用 skill-creator 的循环，针对本项目做两点强化：
1. 确定性步骤（矩阵解析、绘图函数、格式校验）先写脚本，配assertion自动校验，不靠人眼比对
2. 判断性步骤（矫正与否、方法选择、阈值）人工review时重点看"给出的理由是否合理"，而不是"是否和标准答案一致"

每个skill完成草稿后：起草 → 2-3个真实测试prompt → 人工+脚本评审 → 按第5节打分 → 低于B的按第6节对应维度改 → 定稿打包。

---

## 8. 建议开发顺序

1. **bulk-geo-data-prep**（基础层，其他skill的典型数据来源，且相对确定性最高，适合打样验证整个流程）
2. **bulk-deg-analysis**（核心价值最高，且能验证数据契约是否好用）
3. **bulk-enrichment-analysis** / **bulk-ppi-network**（下游消费者，验证契约衔接是否顺畅）
4. **bulk-combat-correction**（相对独立，可插入DEG之前）
5. **bulk-wgcna-network**（判断性最强，最后做，因为前面几个skill跑通后对"判断性步骤怎么写"会更有经验）

---

## 9. 待确认/开放问题

- [ ] GSEA是否要从enrichment-analysis拆出去单独成skill？（先合并，后续按实际触发情况评估）
- [ ] 可视化是否需要独立成 `bulk-viz` skill，还是像现在计划的，每个分析skill自带对应图表 + 共享一份绘图风格reference？（当前默认：不独立成skill，各skill内置，风格文件共享）
- [ ] `bulk-geo-data-prep` 名字你没有直接举例确认过，是否同意用这个名字，或者你有更统一的命名习惯？

---

## 10. 参考对标：omicverse-skills 项目

你提到的PyPI/GitHub项目查到了，是 `Starlitnightly/omicverse`（生态里也叫 `omicclaw`）附带的43个skill，其中bulk RNA-seq相关的部分和我们的架构高度吻合，值得作为对标基准。

> 本地那个 `Bioinformatics-Agent-main` 项目我读不到（本机路径），如果里面也有类似的skill实现，欢迎上传给我，我可以一并对比。

### 10.1 它的bulk RNA-seq skill清单

| Skill | 功能 | 对应我们的家族成员 |
|---|---|---|
| `bulk-deg-analysis` | 基因ID映射、DESeq2归一化、差异表达（默认t-test，可选edgepy/limma）、火山图 | `bulk-deg-analysis` |
| `bulk-deseq2-analysis` | PyDESeq2差异表达、fold-change筛选、GSEA | 并入我们的 `bulk-deg-analysis`（我们不打算按"用哪个包"拆分skill，而是按"分析目的"拆分，包的选择是内部实现细节） |
| `bulk-combat-correction` | pyComBat批次效应校正 | `bulk-combat-correction` |
| `bulk-wgcna-analysis`（底层用PyWGCNA） | 共表达网络、模块检测、hub基因 | `bulk-wgcna-network` |
| `bulk-stringdb-ppi` | STRING PPI网络构建与可视化 | `bulk-ppi-network` |
| `gsea-enrichment` | GSEA富集、基因集格式处理 | 并入我们的 `bulk-enrichment-analysis` |
| `bulk-fastq-quantification` | FASTQ→counts：SRA下载、fastp、STAR+featureCounts | 我们不做（这是上游流程，我们从GEO表达矩阵/counts矩阵开始，不碰fastq） |
| `tcga-preprocessing` | TCGA数据预处理与生存分析 | 未覆盖，值得作为家族第7个成员的候选（见下方开放问题更新） |
| `bulk-to-single-deconvolution` / `bulk-trajblend-interpolation` | bulk转单细胞的解卷积/轨迹插值 | 不在下游分析范围内，跳过 |

**结论**：我们的六个skill划分和它的核心思路一致，说明这个拆分方式是经过验证的、不是我们想当然。主要差异是**技术栈**（它是Python/omicverse一个包统一封装，我们是R/Bioconductor原生包为主）和**数据起点**（它包含fastq→counts的上游步骤，我们明确不做，只从GEO/表达矩阵开始）。

### 10.2 值得直接借鉴的具体经验（已写入第3节各skill边界里）

- **DEG分析**：基因ID映射表要落盘复用、多对一symbol映射保留最高表达那条、样本列名要清洗后再和metadata匹配、统一用DESeq2 size factor做归一化即使最终检验方法不是DESeq2、低表达基因要先过滤再定阈值
- **批次矫正**：矫正前后必须都出PCA图做对比，不能只交付矫正后矩阵
- **富集分析**：GSEA和ORA的输入形态不同（全量排序列表 vs 显著基因子集+背景），是最容易被混用出错的地方；基因集数据库首次要下载，必须显式声明这个网络行为
- **通用**：结果必须落盘成文件（CSV+图片），不能只在对话里展示，这和我们第2节的数据契约要求完全一致，说明契约设计方向是对的

### 10.3 值得注意但先不采纳的地方

- 它的skill是单一大包（omicverse）里的功能封装，本质是"changed 教程notebook为skill指引"，触发描述目前偏"how"（怎么用某个函数）而不是"why/when"（什么场景该用）；我们要吸取这个经验，在写description时更强调触发场景而不是API细节，API细节放进references
- 它不含独立的安全审计/打分机制（至少公开材料里没看到），这是我们计划书比它更完整的地方，继续按第5、6节走

---

## 9.1 待确认问题更新（基于对标结果）— 已确认

- [x] `tcga-preprocessing` 暂不纳入家族，先只覆盖GEO数据源，后续如实际分析涉及TCGA再补第7个成员
- [x] `bulk-deg-analysis` 维持按分析目的合并（不按DESeq2/limma/edgeR拆子skill），内部根据数据类型自动选包

这份计划书定下来之后，我们就可以从 `bulk-geo-data-prep` 开始，按 skill-creator 的流程正式起草第一个 SKILL.md 草案。
