当核心科学问题是**基因排列顺序、倒位或相对物理距离**时，平行的直线标尺比弯曲圆弧更容易精读。`coord_collinear()` 将每条序列排布在独立的水平行（或竖直列）上，同时沿每条标尺完整保留真实 `1..L` 坐标。

## 用交叉连带辨认顺序重排 {#draw}

默认（`axis = "x"`）下，`coord_collinear()` 自上而下水平堆叠参考序列。下图中，A（`100 bp`）与 B（`80 bp`）之间有两条匹配：21 bp（`A 20–40` ↔ `B 30–50`）与 6 bp（`A 70–75` ↔ `B 10–15`）。连带两端严格按真实碱基跨度呈宽窄差异，两者的交叉一眼就能看出这两个位点在 A 和 B 上顺序相反。

{{example:first-collinear}}

两条连带相交代表当前展示行之间的**相对顺序变化**。若要判断单条匹配是否处于反向链倒位，请核对它的 `strand` 与 `strand2` 字段（或用 `layout_sequences(orientation = ...)` 反转其中一行观察）。

## 进阶实战：三条真实噬菌体基因组共线性图 {#adapt}

面对真实基因组时，一次方向翻转往往就能解开大量交叉连带。下例取自 `genome_comparison_example` 的三条噬菌体基因组：通过 `layout_sequences(orientation = c("MT108731.1" = 1, "MT118296.1" = 1, "OQ646790.1" = -1))` 反转底部的 `OQ646790.1`，用 `position_lanes_strand()` 将正负链 CDS 分道排布，并用 `scale_for()` 隔离两套填充标度。

{{example:collinear-intermediate}}

留意底部那条骨架（`OQ646790.1`）：它的末端箭头指向左侧、刻度反向递减，而其上的基因箭头依然保留真实生物链方向，每一条同源连带都精准落在原始坐标上。

## `coord_collinear()` 的核心排布选项 {#shared-axis}

以下五个常用排布选项即可覆盖绝大多数线性共线性布局：

- `axis = "y"`：将水平行旋转为竖直列，适合期刊窄栏纵向排版。
- `layout_sequences(gap = ..., segment_gap = ...)` 控制序列间及同行多段显示窗口之间的物理间距（mm）。
- `align`（`"start"`、`"center"` 或 `"end"`）按端点或中点对齐不等长序列；传入 `anchor = data.frame(seq_id = ..., pos = ...)` 则将所有行按指定同源地标坐标纵向对齐。
- `curvature` 可为骨架施加柔和弧度。
- `layout_sequences(group_by = seq_groups(...))` 配合 `geom_seq_group_label()` 绘制支系分组括线。

当所有行拥有相同起点、相同长度比例且方向一致时，可用一条全局标尺替代重复的逐行刻度：

```{.r}
scale_seq_continuous(
  guide = guide_seq_axis(placement = "shared")
)
```

一旦各行起点不一致（例如使用 `anchor` 对齐后）、方向翻转或启用了 `length_mode = "equal"`，请保留逐行局部刻度轴。

## 解读跨行连接 {#neighbours}

在[四基因组共线性旗舰案例](case-collinear.md)中，一层连带负责连接相邻行，另一层则将跨行远距离匹配优雅绕过中间骨架。遇到反转过的行时，请先看骨架刻度与方向箭头。

> **数据与操作延伸阅读：** [序列排布、窗口与分组](multi-sequence-layout.md)、[特征排布与标签绑定](annotations.md)以及[定量轨带](tracks.md)。

下一节：在[双链配对与酶切视图](collinear-pairs.md)中同时绘制 DNA 互补双链、5′/3′ 极性端与交错酶切边界。

## 旗舰图 {#flagships}

查看四基因组共线性旗舰图如何整合分链 CDS 箭头、相邻与跨行连带以及地标标注。

{{flagships:collinear}}
