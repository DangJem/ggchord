如何跨多物种比较同源生物合成基因簇（`BGCs`）——按保守蛋白家族为基因箭头着色，同时按氨基酸序列一致性为跨簇连接带渐变着色？本 **R2** 实战案例基于 `clinker`（MIT；Gilchrist & Chooi, *Bioinformatics* 2021，`37:2473–2475`；Li et al., *Organic Letters* 2019）五个真菌 burnettramic acid（`bua`）基因簇，使用 `geom_gene()`、`geom_link_ribbon()` 与独立 `scale_for()` 标度完成绘制。

{{figure:practice-bgc-clusters}}

## 单重叠群真菌 BGC 记录与蛋白同源关系 {#inputs}

随包表格 `inst/extdata/practice/clinker_bua_clusters.tsv`、`clinker_bua_genes.tsv`（`42` 个 CDS）与 `clinker_bua_links.tsv`（`29` 条相邻基因簇同源连接）直接解析自 `clinker/examples/` 的五个 MIT GenBank 记录（*Aspergillus burnettii* `scaffold_377`、*A. alliaceus*、*A. mulundensis*、*A. versicolor* 与 *Penicillium vexata*）。两两蛋白序列一致性将核心 `buaA` PKS-NRPS 与修饰酶聚类为九个同源家族。

{{step:practice-bgc-clusters:inputs}}

## 方向对齐的基因箭头与一致性连接带 {#plot}

`layout_sequences(orientation = c("A. burnettii" = -1, "P. vexata" = -1))` 仅在展示层翻转两条反向重叠群，使五个基因簇围绕 `buaA` 保持共线阅读顺序而不改动原始坐标。`geom_link_ribbon()` 将连续氨基酸 `identity_pct` 映射到灰蓝渐变，`geom_gene(position = position_offset(0), shape = "arrow_flush")` 按同源蛋白家族着色，两者各自通过 `scale_for()` 独立控制标度。

## 复现声明 {#reproduction}

- **复现等级**：`R2`（原始 `clinker` MIT 真菌 GenBank 记录并重算两两氨基酸序列一致性；*A. burnettii* 使用其主 `buaA` 重叠群 `scaffold_377`）。
- **坐标域**：一基闭区间基因组坐标（`domain_type = "cell"`，`22.1–27.6 kb` 单重叠群基因座）。
- **关联指南**：[直线共线性](collinear.md)、[六个内源病毒基因组微共线性与多轨比较](practice-virophage-microsynteny.md) 与 [标度与图例](scale-scope.md)。

## 完整代码与图形 {#complete}

{{example:practice-bgc-clusters}}
