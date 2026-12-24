成对比对天然带有方向角色：每条记录都从**查询（query）**区间指向**目标（subject）**区间。`coord_sankey()` 将全部参考序列镜像排布在查询列（左）与目标列（右），把区间匹配化作清晰定向的流向连带，两端宽度严格按各自真实序列长度缩放。

## 追踪一条定向匹配 {#draw}

左右两列同时列出 A 和 B。单条记录将左列查询序列 A 连向右列目标序列 B；其余未参与匹配的镜像副本依然可见，但绝不会凭空虚构反向连带。

{{example:views-sankey}}

若需绘制从 B（查询）指向 A（目标）的匹配，显式提供一行 `seq_id = "B"`、`seq_id2 = "A"` 的记录即可。

## 对照两条区间宽度 {#adapt}

在 21 bp 匹配下方补充一条 6 bp 短匹配（A `70–75` → B `10–15`），宽窄比例对照两列直尺刻度一目了然。

{{example:first-sankey}}

## 调节双列间距、方向箭端与镜像实例 {#copies}

`coord_sankey()` 的关键间距均直接以毫米控制：

- `column_gap` 调节查询列与目标列之间的走廊宽度。
- `row_gap` 与 `group_gap` 控制同列序列间隔及 `seq_groups()` 组间空隙。
- `axis = "x"` 将左右两列转为上下水平双行。
- `geom_link_ribbon(tip = "to")`（或 `"from"` / `"both"`）为连带加上指向箭头。
- 映射 `instance_id`（`"left:<seq_id>"` 或 `"right:<seq_id>"`）可只在一侧标注基因或标签。

> **数据与操作延伸阅读**：[坐标、单位与身份](coordinates-identity.md)、[序列布局、窗口与分组](multi-sequence-layout.md)。

继续阅读：[水平双行、方向箭端与单侧实例注释](sankey-controls.md)。

## 旗舰图 {#flagships}

查看完整的四基因组桑基图旗舰案例，体验镜像骨架、单侧 CDS 标注与相似度着色连带。

{{flagships:sankey}}
