`layout_fusion_grid()` 生成的等距网格适合规整对比，但科研期刊插图常常需要左侧高方总览配右侧宽幅局部放大，或将六个高宽不一的面板精细拼接。**`layout_fusion()`** 允许为每个具名面板显式指定 `[0, 1]` 画布矩形坐标（`xmin`、`xmax`、`ymin`、`ymax`）。

## 用自定义矩形排布面板 {#custom-rectangles}

用一张小表为每个面板定义一行坐标，并在相邻面板间留出清晰通道（此处为 `0.42` 到 `0.48`）用于跨面板连带。在 `ggchord_fusion()` 顶层添加 `geom_link_ribbon()` 会自动锚定到弦图总览与共线性放大面板中序列 A 的真实 `15–60 bp` 区间，同时 `guides = "collect"` 自动归并共享图例。

{{example:fusion-custom-panels}}

## 如何选择合适的 Fusion 排布工具 {#choosing-fusion-layout}

| 排布函数 | 最适用场景 | 核心优势 |
| --- | --- | --- |
| `layout_fusion_grid()` | 规整网格（1×2、2×2、1×3） | 通过 `widths` / `heights` 快速调整比例 |
| `layout_fusion(areas)` | 不对称期刊多面板、插中图、L 形布局 | 对每个面板进行精确 `[0, 1]` 矩形定位 |
| `fusion_magnify_auto()` | 快速构建总览 → 局部放大视图 | 自动派生窗口面板与桥接连带 |

实用建议：在需要绘制跨面板连带的面板之间至少留出 `0.05`–`0.08` 的画布通道，让连带平滑过渡而不遮挡相邻坐标轴标签，并用 `view_ggchord()` 按最终印刷尺寸预览。

> **数据与操作延伸阅读：** [物理尺寸与导出](output.md)以及[溯源、诊断与性能](diagnostics.md)。

继续阅读完整的六面板跨尺度综合实战案例：[六面板比较与序列细节旗舰案例](case-fusion.md)。
