如何以连续厘摩（`0.0` 至小数图谱长度，单位 `cM`）比较两张遗传连锁图谱——在同一幅图中同时呈现全基因组易位点阵与跨染色体标记连线，而不把遗传距离伪装成整数碱基对？本 **R1** 实战案例使用 `ggchord` 的连续坐标域 `domain_type = "point"` 复现 `syntR`（MIT；Ostevik et al., *Molecular Ecology Resources* 2020，`20:1010–1021`）经典的向日葵（*Helianthus annuus* 与 *H. petiolaris*）遗传连锁图谱比较。

{{figure:practice-genetic-linkage-map}}

## 连续 `cM` 输入与零起点坐标 {#inputs}

随包文件 `inst/extdata/practice/syntr_sunflower_maps.tsv.gz`（`1,063` 个共享遗传标记）与 `inst/extdata/practice/syntr_sunflower_lengths.tsv` 直接来自 `syntR` v1.0。在 `as_ggchord_seq()` 中显式声明 `domain_type = "point"` 后，所有小数厘摩长度（`63.68` 至 `135.81 cM`）与零起点标记位置（*H. petiolaris* 上的 `0.0 cM`）均按真实连续坐标精确投影，不引入离散一基单元格偏移。

{{step:practice-genetic-linkage-map:inputs}}

## 点阵与易位三联体双视图 {#plot}

面板 A 用 `coord_dotplot()` 与 `geom_dotplot_point()` 投影全部 `6 × 6` 连锁群，对角线直观展现共线染色体（`Ann08/Pet8`、`Ann09/Pet9`、`Ann15/Pet15`），断裂区块则揭示三染色体互易易位。面板 B 在 `coord_collinear()` 中聚焦 `Ann12`、`Ann16`、`Ann17` 与 `Pet12_16`、`Pet16_17`、`Pet17`，结合 `seq_groups()`、`geom_site()` 标记刻度与 `geom_link_line()` 连线，并以 `ggchord_fusion()` 拼合双视图。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（原始 `syntR` v1.0 MIT 向日葵遗传图谱数据；Ostevik et al. 2020）。
- **坐标域**：零起点连续遗传距离（`domain_type = "point"`，实数区间 `[0, length]`）。
- **关联指南**：[点阵图](dotplot.md)、[直线共线性](collinear.md) 与 [Fusion 组合布局](fusion.md)。

## 完整代码与图形 {#complete}

{{example:practice-genetic-linkage-map}}
