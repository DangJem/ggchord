水平横行只是 `coord_collinear()` 的起点。瘦高期刊栏常需要竖向排布，跨行连带适合微弯避让，序列末端往往需要标明 `5'`/`3'`，而起点一致的序列使用共享全局标尺与物理比例尺会更清爽。

## 切换为竖向列并标注序列末端 {#vertical-and-ends}

设置 `coord_collinear(axis = "y", align = "center")` 即可把序列旋转为竖列，所有图层语法保持不变。在 `geom_link_ribbon()` 上加入 `curvature = 0.25` 可让连带优雅跨过中间序列，搭配 **`annotation_seq_end_line()`** 与 **`annotation_seq_end_label()`** 还能在 `start` / `end` 处直接标出端帽与 `5'`/`3'` 极性。

{{example:collinear-vertical-anchor}}

## 对齐模式、共享标尺与比例尺 {#alignment-and-scalebar}

`coord_collinear()` 支持四种行对齐方式：

- `align = "start"`（默认）：在左端/底端起点对齐全部序列。
- `align = "center"` 或 `align = "end"`：以中点或远端平衡不等长序列。
- `anchor = data.frame(seq_id = ..., pos = ...)`：平移各行，使指定同源坐标在所有序列间笔直对齐。

当所有行共享同一原点与方向时，可用 `guide_seq_axis(placement = "shared")` 合并重复刻度，再叠加 **`annotation_seq_scalebar()`** 物理比例尺和 **`geom_seq_break()`** 断口标记。若 `anchor` 已使各行原点错开，`ggchord` 会拒绝绘制误导性的单一共享原点轴，提示改用逐行坐标轴或相对比例尺。

{{example:collinear-shared-scalebar}}

> **数据与操作延伸阅读**：[序列布局、窗口与分组](multi-sequence-layout.md)、[主题与调色板](themes-palettes.md)。
