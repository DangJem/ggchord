桑基双列图将每条参考序列镜像排布在查询列与目标列，把带方向的区间关系转化为清晰的等宽流带。除默认的竖向双列之外，`coord_sankey()` 还支持切换为水平双行、为连带加装方向箭头端、聚合密集匹配，并借助显示实例标识独立注释左右两列。

## 水平双行、连接聚合与方向箭头端 {#horizontal-and-tips}

设置 `coord_sankey(axis = "x")` 可将双列旋转为上方查询行与下方目标行，特别适合横向宽幅版面。调节 `column_gap` 可拉宽中央连带走廊，调节 `row_gap`（或 `group_gap`）可控制同侧参考之间的间隙。

当成对比对包含数十条紧邻短匹配时，可先用 **`bundle_ggchord_links()`** 将相邻共线性匹配合并为带有 `n_members` 计数的汇总走廊，再于 `geom_link_ribbon()` 设置 `tip = "to"`（或 `"from"`、`"both"`），直接在连带末端呈现查询至目标的方向箭头。

{{example:sankey-horizontal-tips}}

## 按显示实例独立注释查询列与目标列 {#instances}

由于每条参考在桑基图中都会**出现两次**——一次位于左侧查询列，一次位于右侧目标列——`ggchord` 会赋予它们彼此区分的显示实例编号（`"left:<seq_id>"` 与 `"right:<seq_id>"`；当 `axis = "x"` 时则为 `"top:<seq_id>"` 与 `"bottom:<seq_id>"`）。

在任意图层中显式映射 `instance_id`，即可令两侧画面各司其职、清爽不冗余：例如仅在左侧查询列绘制链向 CDS 基因箭头，而仅在右侧目标列标注醒目的粗体序列名称。

{{example:sankey-instance-filter}}

> **数据与操作延伸阅读：** 理解显示实例如何维护单一来源身份见[坐标、实例与身份](coordinates-identity.md)，连接过滤与聚合辅助函数见[证据操作与归并](evidence-operations.md)。
