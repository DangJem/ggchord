`layout_sequences()` 统一控制弦图、共线性图、辐条图、桑基图和多环环形图中的序列顺序、方向、相对长度比例、分组（`seq_groups()`）以及显示窗口。若希望自动减少连带交叉，`suggest_sequence_layout()` 可根据区间连接表给出候选排序与方向建议。

下面各示例比较两条序列 A（100 bp）和 B（80 bp），二者之间有一条从 A 20–40 bp 连向 B 30–50 bp 的匹配。移动或翻转显示序列只会改变画面布局，不会修改来源坐标。

## 翻转一条参考的显示方向 {#direction}

将 B 移到最上方，并按名称反转 A。A 上的箭头现在朝左，连带仍连接 A 的 20–40 bp 和 B 的 30–50 bp。

{{example:order-orientation}}

在不同坐标系中，`layout_sequences()` 还统一控制序列间距（`gap`）、不连续窗口间距（`segment_gap`）以及通过 `seq_groups()` 传递的共享分组（在弦图、共线性图、辐条图和桑基图中对应 `group_gap`，搭配 `coord_circular(rings = "groups")` 和 `layout_ring()` 时则形成同心多环）。在弦图或辐条图中，可在坐标系按序列名称设置 `radius` 和 `curvature`（在 `layout_sequences()` 中设置 `gap`）；对照[按名称指定半径的例子](parameters.md#scalar)可逐项观察变化。

## 用等长的行比较区间占比 {#length}

设置 `length_mode = "equal"` 后，两行的显示宽度相同。端点刻度仍给出各自的全长 100 和 80 bp。21 bp 的区间在 B 这一行所占的比例更大。

{{example:layout-equal}}

这里要分清占比与实际距离。同为 21 bp，在 A 中约占五分之一，在 B 中约占四分之一。两行画得一样长以后，比较碱基数时要读取各行的坐标刻度。

## 选定接收连接的参考副本 {#instances}

`top` 和 `bottom` 两个窗口都显示 A，中间行显示 B。两行连接数据直接给出 `instance_id` 与 `instance_id2`，一条带从上方连向中间，另一条从下方连向中间。

绘图前先读两对实例标识。上方和下方的 A 各与中间的 B 相连一次，由此就能预判两条带分别会落到哪一行。

{{step:layout-instances:addresses}}

现在把这些实例标识分别交给布局和连接层。沿每条带就能找到它指定的副本。

{{example:layout-instances}}

回到[弦图](chord.md)、[共线性图](collinear.md)、[辐条图](radial-synteny.md)、[桑基图](sankey.md)或[多环环形图](circular-rings.md)即可在具体坐标系中应用这些规则，或查阅[坐标与身份](coordinates-identity.md)了解窗口与显示实例。
