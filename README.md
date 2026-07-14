# BulkRNA-seq Skill 家族

面向 Claude 生态（Claude Code / Desktop / Cowork）的 bulk RNA-seq 下游分析 skill 家族，R/Bioconductor
原生实现，覆盖 GEO 数据获取 → 批次矫正 → 差异表达 → 富集分析/PPI网络。六个独立 skill，靠一份统一的数据契约
（固定的目录结构和文件格式）衔接，不共享代码——每个 skill 都可以单独安装、单独使用。

当前进度：**5 / 6 定稿**（见下表）。所有已定稿的 skill 都用真实 GEO 数据（不只是合成测试数据）跑通过完整流程。

## Skill 一览

```
GEO accession(s)
  └─ bulk-geo-data-prep          GSE下载/标准化，多数据集合并，临床元数据抽取
      └─ bulk-combat-correction  跨数据集batch矫正（判断清单 + ComBat/ComBat-seq）
          └─ bulk-deg-analysis   DESeq2/edgeR/limma 自动选型，差异表达
              ├─ bulk-enrichment-analysis   GO/KEGG ORA + GSEA
              └─ bulk-ppi-network            STRING PPI网络 + 拓扑分析

bulk-wgcna-network（共表达网络模块，尚未开始）——独立分支，直接吃表达矩阵，不依赖DEG结果
```

| Skill | 版本 | 打分 | 说明文档 |
|---|---|---|---|
| [bulk-geo-data-prep](bulk-geo-data-prep/) | v1.1 | A 93/100 | [docs/bulk-geo-data-prep.md](docs/bulk-geo-data-prep.md) |
| [bulk-combat-correction](bulk-combat-correction/) | v1 | A 95/100 | [docs/bulk-combat-correction.md](docs/bulk-combat-correction.md) |
| [bulk-deg-analysis](bulk-deg-analysis/) | v1.1 | A 97/100 | [docs/bulk-deg-analysis.md](docs/bulk-deg-analysis.md) |
| [bulk-enrichment-analysis](bulk-enrichment-analysis/) | v1.1 | A 94/100 | [docs/bulk-enrichment-analysis.md](docs/bulk-enrichment-analysis.md) |
| [bulk-ppi-network](bulk-ppi-network/) | v1 | A 92/100 | [docs/bulk-ppi-network.md](docs/bulk-ppi-network.md) |
| bulk-wgcna-network | — | 未开始 | — |

完整索引见 [docs/README.md](docs/README.md)；架构设计和数据契约的唯一真相来源是
[files/bulkrna-skill-family-开发计划书.md](files/bulkrna-skill-family-开发计划书.md)。

## 怎么用

### 安装某个 skill

每个 skill 目录都是自包含的（`SKILL.md` + `references/` + `scripts/` + `tests/`），把整个目录复制到你
Claude 的 skills 目录（个人级或项目级，取决于你用的是 Claude Code / Desktop 的哪种配置）即可。

### 安装依赖

每个 skill 的 `SKILL.md` frontmatter 里的 `compatibility` 字段都声明了它需要哪些 R/Bioconductor 包。
如果打算把整个家族都装上，直接跑仓库根目录的一键安装脚本，会把5个skill的依赖去重后一次装完：

```bash
Rscript install_dependencies.R
```

### 跑测试

每个 skill 都有一套 `testthat` 回归测试（纯合成数据，不需要联网）。跑全部 5 个 skill 的测试：

```bash
Rscript run_all_tests.R
```

单独跑某一个 skill 的测试：

```bash
cd bulk-deg-analysis && Rscript -e 'testthat::test_file("tests/test_bulk_deg_analysis.R")'
```

## 安全说明

`bulk-enrichment-analysis`（KEGG部分）和 `bulk-ppi-network`（STRING）会联网请求外部API，具体域名和触发条件
在各自 `SKILL.md` 的 `compatibility` 字段和 `references/` 里有明确声明；其余三个 skill 完全在本地文件系统
内操作，不需要联网。安全审计清单见开发计划书第6节。

## License

[MIT](LICENSE)
