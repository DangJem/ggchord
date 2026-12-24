当 BLAST 比对结果多达数十甚至数百条时，逐条绘制连带很快会把弦图中心塞成一团乱麻。`coord_chord()` 配合四组工具即可在不改动原始记录的前提下恢复清晰结构：自动减交叉排布（`suggest_sequence_layout()`）、连带聚合（`stat_link_bundle()`）、密度着色（`stat_link_density()`）与分支分组（`seq_groups()`）。

## 自动减交叉并汇总高密匹配 {#bundling}

先用 `suggest_sequence_layout()` 分析序列与连接表，得到推荐的 `order` 与 `orientation`（`1` / `-1`）向量并直接传给 `layout_sequences()`，即可消除大量可避免的交叉。

随后直接对原始连接表叠加两层统计几何：

- **`stat_link_bundle()`** 将相邻共线匹配按箱（`bins`、`min_bundle`）聚合为摘要通道，并暴露计算变量 `after_stat(n_members)` 用于着色。
- **`stat_link_density()`** 计算分箱匹配密度（`normalization = "none"` 或 `"pair_max"`），通过 `after_stat(density)` 突出高密同源热点。

{{example:chord-bundle-density}}

## 用分组间隙、括号与断口区分分支 {#groups-and-breaks}

若序列分属不同分支、物种或质粒家族，向 `layout_sequences()` 传入 `group_by = seq_groups(by = ..., order = ...)`，并用 `coord_chord(group_gap = ...)` 拉开组间角度。

三个轻量图层能进一步打磨分组弦图：

- **`geom_seq_group_label(bracket = TRUE)`** 在各组外侧（或内侧）绘制分组标题与弧形括号。
- **`position_offset_ends(offset, offset2)`** 让连带两端径向退离骨架，避免吞没细骨干线。
- **`geom_seq_break()`** 用斜线（`shape = "slash"`）或锯齿（`"zigzag"`）标注剪接点或省略位点，同时保持来源坐标精确不变。

{{example:chord-groups-breaks}}

> **数据与操作延伸阅读**：[序列布局、窗口与分组](multi-sequence-layout.md)、[证据运算](evidence-operations.md)、[标度作用域](scale-scope.md)。

继续阅读完整四基因组实战案例：[四基因组弦图旗舰案例](case-chord.md)。
