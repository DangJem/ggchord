成对比对天然带有方向性：每条命中都从**查询（query）**区间指向**目标（subject）**区间。`coord_sankey()` 将全部参考序列镜像排布到查询列（左侧）与目标列（右侧），把区间匹配绘成端点宽度严格成比例的有向流带。

## 在镜像双列间比较有向区间宽度 {#draw}

序列 A（100 bp）与 B（80 bp）同时出现在左右两列。下图中，两条记录从左侧查询列 A 流向右侧目标列 B：一条 21 bp 匹配（`A 20–40` → `B 30–50`）与一条 6 bp 匹配（`A 70–75` → `B 10–15`）。另一侧没有匹配经过的镜像副本仍保持可见，绝不虚构反向连接；若要绘制 B（查询）→ A（目标）的命中，只需提供 `seq_id = "B"`、`seq_id2 = "A"` 的显式记录。

{{example:first-sankey}}

## `coord_sankey()` 常用控制参数 {#adapt}

`coord_sankey()` 的主要间距参数直接以毫米控制：

- `column_gap` 拓宽或收紧查询列与目标列之间的连带走廊。
- `layout_sequences(gap = ..., group_gap = ...)` 控制组内序列间距和 `seq_groups()` 分组间距。
- `axis = "x"` 将双列切换为上方（查询）与下方（目标）两条水平行。
- `geom_link_ribbon(tip = "to")`（或 `"from"` / `"both"`）为连带末端添加方向箭头。

## 镜像显示实例 {#copies}

由于每条序列在桑基双列图中出现两次，`ggchord` 固定为查询副本分配显示实例标识 **`"left:<seq_id>"`**，为目标副本分配 **`"right:<seq_id>"`**（即使在 `axis = "x"` 水平模式下亦然）。在 `geom_gene()` 或 `geom_seq_label()` 中映射 `instance_id`，即可只在单侧展示基因或标签，避免双侧重复。

> **数据与操作延伸阅读：** [坐标、实例与标识](coordinates-identity.md)以及[序列排布、窗口与分组](multi-sequence-layout.md)。

下一节：在[水平双行、方向箭头端与单侧实例注释](sankey-controls.md)中实战水平双行、连带聚合与按实例筛选标注。

## 旗舰图 {#flagships}

查看整合镜像骨架、单侧 CDS 标签与一致性着色连带的四基因组双列区间旗舰图。

{{flagships:sankey}}
