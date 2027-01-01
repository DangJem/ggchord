如何在原生氨基酸（`aa`）坐标下直接比较不同蛋白的多结构域架构，并配套展示成员数据库的匹配显著性？本 **R1** 实战案例直接读取 `inst/extdata/` 中以 CC0-1.0 许可保存的真实 UniProt / InterPro Pfam 注释，绘制人源 **BRCA2**（`P51587`，`3,418 aa`）与 **PKA 催化亚基 alpha**（`P00517`，`351 aa`）。

{{figure:practice-protein-domains}}

## 原生 `aa` 坐标下的源注释 {#inputs}

`read_signature_matches()` 将 `P51587-signatures.tsv`（`13` 个 Pfam 命中：七个 `PF00634` BRC 重复单元、螺旋区、`OB1`、Tower、`OB2`、`OB3` 与 `TR2`）与 `P00517-signatures.tsv`（蛋白激酶结构域）直接读入 `domain_type = "cell"` 区间表，无需转换为核苷酸坐标。各结构域的 Pfam E-value（`source_score`）转换为 `-log10(E)` 用于上方置信度轨带。

{{step:practice-protein-domains:inputs}}

## 结构域区块与置信度轨 {#plot}

在 `coord_collinear(axis = "x", fit = "labels")` 上，`geom_feature(shape = "block", position = position_offset(0))` 沿多肽骨架直接绘制结构域色块，配合自动避让的 `geom_feature_label()` 标注以及上方的 `geom_track_col()` `-log10(E)` 柱状轨。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（UniProt `P51587` 与 `P00517` 原始缓存 InterPro/Pfam 注释，CC0-1.0；详见 `inst/extdata/signature-sources.json`）。
- **坐标域**：原生一基闭区间氨基酸（`aa`）坐标。
- **相关指南**：[共线性特征](collinear-features.md)、[特征形状](feature-shapes.md)与[序列生物学](sequence-biology.md)。

## 完整代码与成图 {#complete}

{{example:practice-protein-domains}}
