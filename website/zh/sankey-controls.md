一旦桑基双列比较超出两条教学序列，马上就会遇到两个常见需求：用宽幅横向排布配合方向箭头清晰展现流向，以及把基因或序列名仅标注在镜像双列的一侧，避免视觉重复。

## 水平双行、命中聚合与方向箭头端 {#horizontal-and-tips}

设置 `coord_sankey(axis = "x")` 会把查询端排在上方、目标端排在下方。面对密集比对时，先用 **`bundle_ggchord_links()`** 将邻近共线命中聚合为携带 `n_members` 计数的汇总通道，再用 `geom_link_ribbon(tip = "to")` 为连带加上指向目标端的利落箭头。

{{example:sankey-horizontal-tips}}

## 分别标注查询侧与目标侧实例 {#instances}

桑基图中的每条序列始终拥有两个显示实例标识：查询侧为 **`"left:<seq_id>"`**，目标侧为 **`"right:<seq_id>"`**。无论纵向（`axis = "y"`）还是横向（`axis = "x"`），这两个规范前缀都固定为 `"left:"`（查询侧 / 顶行）与 `"right:"`（目标侧 / 底行），确保旋转方向时代码无需改写。在 `geom_gene()` 或 `geom_seq_label()` 中映射 `instance_id`，即可只在查询侧绘制带链向基因箭头，而在目标侧保持清爽的序列名称。

{{example:sankey-instance-filter}}

> **数据与操作延伸阅读：** [坐标、实例与标识](coordinates-identity.md)以及[证据操作与溯源](evidence-operations.md)。

继续阅读完整四基因组实战案例：[四基因组双列区间图旗舰案例](case-sankey.md)。
