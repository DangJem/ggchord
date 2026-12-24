基础共线性图默认将序列自左向右水平排布。但在真实科研配图中，你常常需要适配狭长栏宽的竖向堆叠、绕开中间行的弯曲连带、5'/3' 端头标记、全局共享坐标尺以及显式物理比例尺。本课系统介绍 `coord_collinear()` 中的这些排布与标注控制项。

## 切换为竖直列并标记序列两端 {#vertical-and-ends}

设置 `coord_collinear(axis = "y")` 即可将序列主轴旋转为竖直方向，同时保持基因箭头、连带与轨带语法完全一致。当连带需要跨越中间序列时，在 `geom_link_ribbon()` 中添加适度 `curvature`，即可令连带优雅绕过走廊而非生硬横穿无关基因。

为使每条序列的起止方向一目了然，可配合使用两类端头注释层：

- **`annotation_seq_end_line()`** 在 `ends = "start"`、`"end"` 或 `"both"` 绘制利落的端头封口线。
- **`annotation_seq_end_label()`** 在端头外侧添加按源端 `start` 与 `end` 命名的标签（如 `labels = c(start = "5'", end = "3'")`）。

{{example:collinear-vertical-anchor}}

## 对齐模式、共享坐标尺与比例尺 {#alignment-and-scalebar}

`coord_collinear()` 支持四种水平或竖直行对齐策略：

- `align = "start"`（默认）：各行在起点边界齐平。
- `align = "center"` 或 `align = "end"`：围绕公共中点或终点平衡长度不一的参考序列。
- `anchor = data.frame(seq_id = ..., pos = ...)`：平移各行，使指定的同源地标坐标在所有序列上垂直对齐。

当所有行共享同一坐标原点、比例尺与方向（`align = "start"` 且朝向一致）时，可通过 `scale_seq_continuous(guide = guide_seq_axis(placement = "shared"))` 将重复的逐行刻度尺收拢为底部一条共享坐标尺。由于锚点对齐会主动偏移各行原点，`ggchord` 出于科学严谨性会拒绝在原点不一致时绘制单一共享原点轴——此时应改用逐行独立坐标轴或相对物理长度的 **`annotation_seq_scalebar()`**。

{{example:collinear-shared-scalebar}}

> **数据与操作延伸阅读：** 多序列显示方向与局部窗口裁剪见[序列布局、窗口与分组](multi-sequence-layout.md)，主题排版与字号定制见[样式、主题与配色](styling.md)。
