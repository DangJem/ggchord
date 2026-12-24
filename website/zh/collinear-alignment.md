水平横行只是 `coord_collinear()` 的起点。狭长期刊版面常常需要竖直列排布，基因簇比较常希望将所有基因组按同一个保守标记基因（`anchor`）纵向对齐，而起点一致的多行则适合用单一共享标尺和物理比例尺替代重复刻度。

## 切换为竖直列并标注序列两端 {#vertical-and-ends}

传入 `coord_collinear(axis = "y", align = "center")` 即可将序列转为竖直列，其余图层语法保持不变。在 `geom_link_ribbon()` 上设置 `curvature = 0.25` 可使跨行连带自然弯拱，而 **`annotation_seq_end_line()`** 与 **`annotation_seq_end_label()`** 会在 `start` 和 `end` 两端直接绘制延长线与 `5'`/`3'` 极性标签。

{{example:collinear-vertical-anchor}}

## 按同源 `anchor` 基因纵向对齐不等长位点 {#anchor-alignment}

常规的 `align = "start"`（默认）、`"center"` 或 `"end"` 按序列端点或中点对齐。但在比较长度各异的操纵子或基因簇时，我们通常希望让某个保守标记基因（例如 `recA`）在所有基因组中对齐到同一条竖直线上。

只需向 **`coord_collinear(anchor = ...)`** 传入一张包含 `seq_id` 与 `pos` 的小表：每条序列都会水平平移使其锚点落到同一纵轴上，同时各自保留真实的 `1..L` 局部刻度数字。

{{example:collinear-anchor-demo}}

## 共享标尺、物理比例尺与断口标记 {#alignment-and-scalebar}

当各行拥有相同起点与方向（未启用逐行 `anchor` 平移或方向翻转）时，可用 `guide_seq_axis(placement = "shared")` 合并重复刻度，加上物理 **`annotation_seq_scalebar()`**，并用 **`geom_seq_break()`** 标示被省略的区段。如果 `anchor` 已将各行起点错开，`ggchord` 会拒绝绘制具有误导性的单一共享标尺，提示你改用逐行局部刻度或相对比例尺。

{{example:collinear-shared-scalebar}}

> **数据与操作延伸阅读：** [序列排布、窗口与分组](multi-sequence-layout.md)以及[主题与调色板](themes-palettes.md)。

继续阅读完整四基因组实战案例：[四基因组共线性图旗舰案例](case-collinear.md)。
