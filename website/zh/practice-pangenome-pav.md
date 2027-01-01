如何在参考基因簇正下方绘制按位置对齐的三态泛基因组基因存在/缺失（`PAV`）矩阵——明确区分存在（`Present`）、真实缺失（`Absent`）以及未装配/重叠群截断（`NA`）？本 **R2** 实战案例使用 `geom_track_rect()` 与 `geom_track_col()`，将五个真菌 `bua` 基因簇（`clinker` MIT；Gilchrist & Chooi 2021）的真实同源占据情况投影到完整的 *Aspergillus alliaceus* 参考基因座上。

{{figure:practice-pangenome-pav}}

## 三态 PAV 语义（`Present`、`Absent`、`NA`） {#inputs}

以完整的 `27,584 bp` *A. alliaceus* 基因座（`9` 个保守基因家族）为参考坐标系，每个物种行准确记录各基因的三种状态：检测到同源基因记为 `Present`；完整单重叠群簇内的真实基因丢失记为 `Absent`（如 *A. versicolor* 缺失 `Ank`、*P. vexata* 缺失 `Ank`/`buaB`）；因重叠群截断而未观测到的区段保留为 `NA`（如 *A. burnettii* `scaffold_377` 左侧四个未覆盖基因）。

{{step:practice-pangenome-pav:inputs}}

## 多行位置矩阵轨与占据汇总 {#plot}

`geom_gene()` 与 `geom_gene_label()` 绘制参考基因簇及名称，上方 `geom_track_col()` 汇总各基因在五个物种中的出现次数（`2` 至 `5`），下方仅用一层 `geom_track_rect()` 即按精确基因组 `[start, end]` 区间绘出五物种三态矩阵，并借助离散标度 `scale_fill_manual(..., na.value = "#CBD5E1")` 将真实生物学缺失与装配未覆盖严格区分开来，不虚构零值。

## 复现声明 {#reproduction}

- **复现等级**：`R2`（源自 `clinker/examples/` 五份 MIT 真菌 GenBank 记录，显式保留三态 `Present` / `Absent` / `NA` 溯源语义）。
- **坐标域**：一基闭区间基因组坐标（`domain_type = "cell"`，`27,584 bp` *A. alliaceus* `NW_022474703` 参考基因座）。
- **关联指南**：[真菌 burnettramic acid 生物合成基因簇比较](practice-bgc-clusters.md)、[直线轨道](collinear-tracks.md) 与 [标度与图例](scale-scope.md)。

## 完整代码与图形 {#complete}

{{example:practice-pangenome-pav}}
