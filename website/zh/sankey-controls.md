当桑基图进入真实多基因组比较时，最常遇到两类排版需求：一是改用横向双行并标注流向箭端以适应宽幅版面；二是只在左列或右列单侧添加注释，避免基因和序列名在两侧重复堆砌。

## 水平双行、连带聚合与方向箭端 {#horizontal-and-tips}

设置 `coord_sankey(axis = "x")` 可将查询列放在上方、目标列放在下方。面对密集比对时，先用 **`bundle_ggchord_links()`** 把邻近共线匹配聚合成带有 `n_members` 的通道，再用 `geom_link_ribbon(tip = "to")` 在末端加上清晰的方向箭尖。

{{example:sankey-horizontal-tips}}

## 为查询列与目标列分别添加注释 {#instances}

桑基图中的每条参考都拥有两个展示实例标识：`"left:<seq_id>"` 与 `"right:<seq_id>"`（`axis = "x"` 时对应 `"top:<seq_id>"` / `"bottom:<seq_id>"`）。在 `geom_gene()` 或 `geom_seq_label()` 中显式映射 `instance_id`，即可只在左列画出基因箭头、只在右列标注序列名称。

{{example:sankey-instance-filter}}

> **数据与操作延伸阅读**：[坐标、单位与身份](coordinates-identity.md)、[证据运算](evidence-operations.md)。
