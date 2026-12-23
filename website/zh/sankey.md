成对比对天然包含两种角色：发起查询的**查询序列（query）**和与之比对的**目标序列（subject）**。`coord_sankey()` 将全部参考序列镜像排布到左侧查询列与右侧目标列，让你从左向右清晰追踪有向区间流向，且带体宽度严格按真实序列长度缩放。

## 追踪一条有向比较 {#draw}

两条序列同时出现在左右两列。这条匹配把左侧查询列上的 A 连到右侧目标列上的 B；未连线的其余副本仍保留在位，供反向观测使用。

{{example:views-sankey}}

若要展示以 B 为查询、A 为目标的匹配，请显式提供一行 `seq_id = "B"` 且 `seq_id2 = "A"` 的记录。镜像副本本身绝不会凭空制造观测关系。

## 比较两条区间的宽度差异 {#adapt}

加入从 A（70–75 bp）连向 B（10–15 bp）的第二条匹配后，6 bp 跨度与上方 21 bp 跨度形成直接对比。连接带的每一端都严格按各自所在序列标尺的真实长度决定宽度。

{{example:first-sankey}}

## 调节列距、行距、方向箭尖与镜像实例 {#copies}

`coord_sankey()` 直接以毫米为单位控制几何布局：

- `column_gap` 调节查询列与目标列之间的水平距离（如 `coord_sankey(column_gap = 30)`）；
- `row_gap` 控制每列内部序列之间的竖直间距，`group_gap` 按 `seq_groups()` 分隔不同序列组；
- `axis = "x"` 可将左右双列旋转为上下双排；
- 在 `geom_link_ribbon()` 上设置 `tip = "to"`（或 `"from"` / `"both"`）可突出流向箭头；
- 若只给某一侧镜像副本添加注释，通过 `instance_id`（`"left:<seq_id>"` 或 `"right:<seq_id>"`）显式指定目标副本。

> **数据与操作延伸阅读：** 选择镜像副本见[坐标、单位与身份](coordinates-identity.md)，两列同步排序与分组见[序列布局、窗口与分组](multi-sequence-layout.md)。

继续阅读[比较四种多序列坐标系](multi-sequence-views.md)。

## 旗舰图 {#flagships}

查看整合镜像骨架、定向实例标签与有向同源连带的四基因组桑基旗舰图。

{{flagships:sankey}}
