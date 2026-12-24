所有多序列坐标系（`coord_chord()`、`coord_collinear()`、`coord_spokes()`、`coord_sankey()` 与多环 `coord_circular()`）共用同一套序列排布控制器：**`layout_sequences()`**。调整序列的顺序、正反方向、显示窗口或分组，绝不会篡改底层的真实生物坐标——刻度、基因区间和连带始终保留原本的 `1..L` 位置。

## 控制排列顺序、展示方向与长度模式 {#order-orientation}

`layout_sequences()` 的四个核心参数决定了参考序列在画布上的排布方式：

- **`order`**：字符向量，明确指定序列（或显示窗口 `instance_id`）的展示顺序。
- **`orientation`**：由 `1`（正向）和 `-1`（反向）构成的命名向量，例如 `orientation = c(Phage_B = -1)`。反转序列只翻转其**展示方向**以消除连带交叉，不会改写任何基因的生物链 `strand` 或坐标数值。
- **`length_mode`**：默认 `"proportional"` 严格按真实 bp/aa 长度成比例绘制；当分子长度相差悬殊时，可设为 `"equal"` 使各骨架占据相同视觉长度。
- **`group_by = seq_groups(by = ..., order = ...)`**：按支系、物种或环层对参考序列分组，进而配合坐标系的 `group_gap` 与 `geom_seq_group_label(bracket = TRUE)` 添加分组括线。

## 用显示窗口裁剪局部而不改写坐标 {#windows}

分析长染色体时，常常需要省略中间无关区段或只展示两个局部区域，但又不希望把所有基因重新从 1 开始编号。只需向 `layout_sequences()` 传入 `windows` 表（包含 `instance_id`、`seq_id`、`start`、`end`，在共线性图中还可用可选的 `row_id` 将两段保留在同一行），再用 **`geom_seq_break()`** 在省略处标出断口即可。

{{example:fundamentals-sequence-layout}}

仔细观察上图中的 `Phage_A` 与 `Phage_B`：

1. `Phage_A` 在同一行上拆分为两个显示实例（`Phage_A_left` 展示 `1..400`，`Phage_A_right` 展示 `550..1000`），中间以 `double_slash` 断口隔开，右侧区段依然从刻度 `550` 延续，而非重置回 `1`。
2. `Phage_B` 启用了反向展示（`orientation = c(Phage_B = -1)`），骨架箭头自右向左，刻度从 `900` 递减至 `1`。由于 `links` 中记录了 `strand2 = "-"`，反转 `Phage_B` 后连带自然展开不再扭转。

## 区分显示实例与来源序列 {#instances}

当同一条来源序列在图中出现多次时（例如拆成 `Phage_A_left` 与 `Phage_A_right` 两段窗口，或在 `coord_sankey()` 中镜像到左右两列），每个可见副本都拥有唯一的 **`instance_id`**，同时共享同一个 **`seq_id`**。在基因或标签图层中映射 `instance_id`，即可精准指定作用于哪一个副本，无需复制或改动源表。

有一条结构约束需要注意：在 `coord_collinear()` 中，`windows` 里的 `row_id` 与 `group_by = seq_groups()` 都会分配行位置，不能同时混用。分段同行用 `windows` + `row_id`，整条序列按支系聚簇用 `group_by = seq_groups()`。

> **数据与操作延伸阅读：** 参见[序列排布、窗口与分组](multi-sequence-layout.md)以及[坐标、实例与标识](coordinates-identity.md)。

下一节：在[基因分道、标签绑定与统一侧向词汇](fundamentals-annotations.md)中学习特征防重叠分道与标签绑定。
