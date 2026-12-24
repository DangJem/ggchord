当弦图比较大型基因组或数百条 BLAST 匹配时，逐条绘制的连接带很快会叠成难以辨读的线团。本课介绍 `coord_chord()` 中面向真实高密数据的四类核心工具：自动降交叉排布（`suggest_sequence_layout()`）、区间连线聚合（`stat_link_bundle()`）、连线密度热区（`stat_link_density()`），以及分组扇区与断轴记号（`seq_groups()`、`geom_seq_group_label()`、`geom_seq_break()` 与 `position_offset_ends()`）。

## 降低交叉并汇总密集匹配 {#bundling}

在调整配色之前，先检查序列顺序与显示方向是否引入了本可避免的交叉。`suggest_sequence_layout()` 会分析参考表与连接表，直接返回推荐的 `order` 排序向量与 `orientation` 显示方向向量（`1` 或 `-1`），可直接传入 `layout_sequences()`。

随后，当数百条短匹配聚集在同一条共线性走廊时，可将原始 `geom_link_ribbon()` 替换为两类统计连接层：

- **`stat_link_bundle()`** 将相邻连接按分箱聚合为走廊带（由 `bins` 与 `min_bundle` 控制），并暴露 `after_stat(n_members)` 等统计变量供填充色或透明度映射。
- **`stat_link_density()`** 评估每对序列上的分箱连接密度（`normalization = "none"` 或 `"pair_max"`），并暴露 `after_stat(density)` 以立刻凸显同源热点区。

{{example:chord-bundle-density}}

## 用分组留白、括号标题与断轴标记区分进化支 {#groups-and-breaks}

具有亲缘关系的序列往往分属不同进化支、物种或质粒家族。向 `layout_sequences()` 传入 `group_by = seq_groups(by = ..., order = ...)` 可将圆周划分为逻辑分组，再由 `coord_chord(group_gap = ...)` 在组间插入更大角度留白，而不撑大组内间距。

三类配套图层进一步提升分组弦图的出版质感：

- **`geom_seq_group_label()`** 在每组圆弧外侧或内侧添加支系或家族标题（可开启 `bracket = TRUE` 绘制括号）。
- **`position_offset_ends(offset, offset2)`** 将连带两端沿径向微偏离骨架，防止色带遮盖纤细的骨架或基因轨。
- **`geom_seq_break()`** 在不改变原始坐标的前提下，用 `"slash"` 或 `"zigzag"` 记号标明骨架上的非连续位点或拼接断点。

{{example:chord-groups-breaks}}

> **数据与操作延伸阅读：** 序列排序、窗口裁剪与多实例排布见[序列布局、窗口与分组](multi-sequence-layout.md)，连线聚合辅助函数见[证据操作与归并](evidence-operations.md)，多图例作用域见[轨带与视觉标度作用域](scale-scope.md)。
