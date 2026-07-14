# 交接说明：BulkRNA-seq 下游分析 Skill 家族

> 这是一份给 Claude Code 的交接文档，总结了在 claude.ai 网页对话里已经做完的设计和草稿工作，
> 以及接下来需要在本地环境（有 R/Bioconductor）里继续完成的事情。完整设计细节以
> `bulkrna-skill-family-开发计划书.md` 为准，这份文档是执行摘要，不是替代品。

---

## 1. 这个项目是什么

给用户自己（以及未来可能分发给第三方）做的一套 **bulk RNA-seq 下游分析 Skill 家族**，覆盖范围是：
GEO公共数据获取 → 批次矫正 → 差异表达分析 → WGCNA共表达网络 → 富集分析/GSEA → STRING PPI网络。
**不包括** fastq→counts的上游流程、也不包括TCGA（暂定，见开放问题）。

采用的架构是**六个独立skill**（不是一个大skill），靠一份统一的数据契约（固定的文件格式和目录结构）
互相衔接。技术栈以 **R/Bioconductor 原生包为主**（DESeq2/limma/edgeR/WGCNA/clusterProfiler/STRINGdb），
必要时可用Python等价工具补充。分发目标是Claude生态（Claude Code/Desktop/Cowork）。

设计过程中对标过一个已有的同类项目 `Starlitnightly/omicverse`（PyPI包名`omicverse-skills`），
它的skill划分方式和我们高度一致（验证了六个skill的拆分思路是合理的），主要差异是它是纯Python生态、
我们是R原生生态；它的一些实现细节（基因ID映射、批次矫正要出前后对比图、GSEA/ORA输入不能混用等）
已经被吸收进我们的设计里。

---

## 2. 当前文件清单

### 2.1 计划书（项目级设计文档，最高优先级参考）

**`bulkrna-skill-family-开发计划书.md`**

内容包括：六个skill的完整总览和依赖关系图、统一数据契约的具体格式定义（第2节）、
每个skill的详细边界（做什么/不做什么/触发条件/常见坑，第3节）、技术栈策略（第4节）、
**打分机制**（功能价值/稳定性/易操作性/安全性四维度，0-100分+ABCDF等级，第5节）、
**安全审计清单**（第6节，分发给第三方前必查）、开发测试流程（第7节）、建议开发顺序（第8节）、
尚未解决的开放问题（第9节）、与omicverse-skills的详细对比（第10节）。

**这份文档是唯一的真相来源（source of truth）**，之后新开发的每个skill都要先对照这份文档的
第3/5/6节，不要凭记忆重新发明设计。

### 2.2 第一个skill草稿：`bulk-geo-data-prep/`

家族里第一个、目前唯一完成草稿的skill，负责从GEO下载并标准化表达矩阵和样本元数据，
是其余五个skill的典型数据来源。**状态：v1草稿，尚未在真实R环境里跑过测试**（写这份草稿的
沙盒环境没有装R，无法执行验证）。

```
bulk-geo-data-prep/
├── SKILL.md                          # 主文件：workflow、决策要点摘要、输出契约、常见坑、依赖声明
├── references/
│   ├── data-source-decision.md       # 核心决策树：NCBI官方RNA-seq counts服务 → series matrix
│   │                                    是否为raw counts的判定 → supplementary files兜底；
│   │                                    含NCBI服务的真实下载URL格式和已知局限性
│   └── clinical-metadata.md          # 临床/表型元数据两条提取路径：series matrix的
│   │                                    characteristics_ch1字段（低风险，自动解析）vs
│   │                                    supplementary临床文件（高风险，必须做ID对齐确认，
│   │                                    禁止按行顺序静默拼接）
├── scripts/
│   ├── fetch_geo_expression.R        # 主抓取脚本：try_ncbi_generated_counts() →
│   │                                    fetch_series_matrix() + looks_like_raw_counts()判定 →
│   │                                    try_supplementary_counts() 兜底；含gene ID映射函数
│   │                                    map_gene_ids()（用AnnotationDbi + org.Hs/Mm/Rn/Dm.eg.db）
│   └── parse_sample_metadata.R       # clean_sample_names()清洗样本列名；
│                                        parse_characteristics()解析characteristics_ch1；
│                                        reconcile_clinical_ids()做临床文件ID对齐，
│                                        找不到可靠共有键时返回matched=NULL，绝不按行序兜底
```

脚本里凡是标了 `# REVIEW BEFORE RUNNING` 注释的地方，都是需要人工/Claude Code判断介入的点
（比如一个GSE对应多个平台矩阵时选哪个、supplementary files里多个候选文件选哪个），
不是可以完全自动化跑过去的黑盒。

---

## 3. 待办事项（按优先级）

1. **在真实R/Bioconductor环境里测试`bulk-geo-data-prep`**：安装依赖
   （`GEOquery`, `Biobase`, `AnnotationDbi`, `org.Hs.eg.db`等，见`SKILL.md`的`compatibility`字段），
   用以下几个真实GSE号跑通两个脚本，检查输出是否符合计划书第2.2节的数据契约格式：
   - `GSE52778`（人类气道平滑肌细胞，地塞米松处理，经典DESeq2教程数据集，单数据集简单case）
   - `GSE60450`（小鼠乳腺细胞，6组设计，测试复杂metadata解析）
   - `GSE3524` + `GSE13601`（两个人类口腔鳞癌数据集，测试多数据集场景，为下一步
     `bulk-combat-correction`的输入衔接做验证）
   - 还需要补充一个"series matrix只有标准化值、raw counts要去supplementary files找"的边缘case
     （data-source-decision.md里提到Biostars上有真实例子如GSE116904，需要先确认一个干净可用的）
   - 还需要补充大鼠、果蝇物种的测试用例（用户要求至少支持这两个物种，目前还没有对应测试数据）

2. **按 skill-creator 的评估流程走一遍**：起草测试prompt → 跑 → 人工+脚本双重评审
   → 按计划书第5节的四维度打分 → 低于B的按第6节安全清单/对应维度问题修改 → 迭代。
   `skill-creator`本身在 `/mnt/skills/examples/skill-creator/SKILL.md`（如果Claude Code
   有权限访问对应目录）里有完整的测试/评分/迭代/打包流程可以直接复用。

3. **测试通过后，按计划书第8节的顺序开发下一个skill**：`bulk-deg-analysis`（核心价值最高，
   且能验证`bulk-geo-data-prep`产出的数据契约是否好用），然后是
   `bulk-enrichment-analysis`/`bulk-ppi-network`（下游消费者，验证契约衔接），
   然后`bulk-combat-correction`，最后`bulk-wgcna-network`。每个skill开工前都先看计划书第3节
   对应的边界描述和常见坑清单。

4. **安全审计**：每个skill定稿前，逐条过一遍计划书第6节的清单，尤其
   `bulk-ppi-network`（唯一联网调用STRING API的skill）和涉及自由文本字段解析的地方
   （GEO characteristics/supplementary临床文件）。

---

## 4. 尚未拍板的开放问题（计划书第9节，需要用户后续决定）

- GSEA要不要从`bulk-enrichment-analysis`拆成独立skill（目前先合并，按实际触发情况再评估）
- 可视化要不要独立成`bulk-viz` skill（目前默认：不独立，各skill内置图表+共享绘图风格reference）
- 是否要把TCGA数据预处理+生存分析补充为家族第7个成员（用户已明确表示"先不加，后续有需要再补"）

---

## 5. 其他背景信息

- 用户提到过本地有一个参考项目 `Bioinformatics-Agent-main`（Windows本地路径），
  网页对话环境读不到本机文件，未能对比；如果Claude Code这边能访问到，可以补充对比一下
  它和当前设计有没有值得借鉴或需要调整的地方。
- 分发场景是"第三方用户自行安装到自己的Claude里用"，所以安全审计和数据契约的完整性
  从一开始就是和功能开发同等优先级的事，不是收尾才补的东西——这条原则贯穿整个计划书，
  新开发skill时也要延续。
