如何在同一共享基因组座标上展示多条真核转录本异构体——区分较细的 UTR 外显子、较粗的编码序列（`CDS`）块、起始/终止密码子位点以及真实 RNA-seq 剪接连接？本 **R1** 实战案例基于 `ggtranscript`（MIT；Zhang et al., *Bioinformatics* 2022，`38:4844–4845`）的 Ensembl 人类 `SOD1` 四条转录本与实测 GTEx 剪接连接，使用分层 `geom_feature()`、`geom_site()` 与 `geom_link_line()` 完成绘制。

{{figure:practice-transcript-isoforms}}

## 基因座相对坐标与元件拆分 {#inputs}

随包表格 `inst/extdata/practice/ggtranscript_sod1_annotation.tsv`（`43` 行）与 `inst/extdata/practice/ggtranscript_sod1_junctions.tsv`（`5` 条 GTEx 剪接连接）跨越 `chr21:31,659,666–31,668,931`（`9,266 bp`，`+` 链）。将坐标平移至 `1..9266` 并通过 `scale_seq_continuous()` 还原为基因组 Mb 刻度，使四条转录本行（`SOD1-201` 至 `SOD1-204`）的外显子、`CDS`、密码子与剪接连接保持严格对齐。

{{step:practice-transcript-isoforms:inputs}}

## 分层 UTR/CDS 厚度与剪接弧线 {#plot}

每条转录本行以 `geom_seq(shape = "line")` 表示内含子骨架。两层叠加的 `geom_feature()` 分别绘制较细的 UTR/非编码外显子（`thickness = 2.6`）与较粗的编码 `CDS` 块（`thickness = 5.2`），`geom_site(shape = "lollipop")` 标注起始与终止密码子，`geom_link_line(side = "positive", arc_scale = "sqrt")` 则按 `mean_count` 映射 GTEx 剪接弧线粗细。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（原始 `ggtranscript` v1.0.0 MIT `sod1_annotation` 与 `sod1_junctions`；Zhang et al. 2022）。
- **坐标域**：一基闭区间基因组坐标（`domain_type = "cell"`，人类 `chr21` 上 `9,266 bp` 区段）。
- **关联指南**：[直线共线性](collinear.md)、[可变外显子跳跃双向剪接弧线图](practice-splice-sashimi.md) 与 [人类 BRCA2 与 PKA 的 Pfam 结构域架构](practice-protein-domains.md)。

## 完整代码与图形 {#complete}

{{example:practice-transcript-isoforms}}
