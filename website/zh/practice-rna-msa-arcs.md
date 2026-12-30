如何在一个对齐网格内同时呈现真实 RNA 多序列比对、信息量 bits 序列 Logo、共识序列、列保守性柱状轨带以及嵌套的 Watson–Crick 二级结构碱基配对弧？本 **R1** 实战案例直接取自 Rfam `RF00005` 种子比对（CC0 公有领域），展示八条代表性 tRNA（`77` 列）及全部 `21` 对经典三叶草碱基配对。

{{figure:practice-rna-msa-arcs}}

## Rfam `RF00005` tRNA 比对与 `SS_cons` 碱基配对 {#inputs}

`read_aligned_fasta()` 载入八条对齐后的 tRNA 序列（`AB003409.1` 至 `Z36079.1`，保留包含可变环空位在内的全部 `77` 个非空比对列）；由 Rfam `SS_cons` WUSS 记号解析出的 `21` 对平衡碱基配对自然划分为四段经典三叶草茎区：`Acceptor stem`（`7` 对）、`D-stem`（`4` 对）、`Anticodon stem`（`5` 对）与 `T-arm stem`（`5` 对）。

{{step:practice-rna-msa-arcs:inputs}}

## 嵌套二级结构配对弧、信息量 Logo 与保守性轨带 {#plot}

在 `coord_grid()` 中，`geom_grid(alphabet = "RNA", alpha = 0.32)` 配合 `scale_fill_residue("RNA")` 使残基网格保持柔和底色，同时让 `geom_logo(method = "bits")` 在 tRNA 高度保守地标位点（`U8`、`A14`、`G18`-`G19`、`U33`、`G53`-`C56`）清晰凸显；`geom_link_line(route = "arc", coord_space = "column", side = "positive")` 在顶行上方绘制全部 `21` 对嵌套三叶草配对弧，下方衔接 `geom_consensus()` 与 `geom_track_col()` 香农保守性柱状轨带。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（对齐 tRNA 序列与 `SS_cons` 二级结构均直接提取自 Rfam `RF00005` 种子比对［CC0-1.0 公有领域］；Kalvari et al. 2021 *Nucleic Acids Research* 49:D192-D200）。
- **坐标域**：1-based 对齐列坐标（`coord_space = "column"`，`77` 列），并保留各序列去空位后的原始位点索引。
- **相关指南**：[比对网格](grid-guide.md)、[网格注释](grid-annotations.md)与[人类 CTCF 结合基序与反向互补 Logo](practice-ctcf-motif.md)。

## 完整代码与成图 {#complete}

{{example:practice-rna-msa-arcs}}
