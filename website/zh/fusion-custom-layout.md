`layout_fusion_grid()` 擅长整齐划一的行列网格，但发表级插图往往需要把左侧偏方正的全局圆图与右侧宽幅的局部共线性放大图混排。**`layout_fusion()`** 允许你直接用 `[0, 1]` 归一化画布坐标（`xmin`、`xmax`、`ymin`、`ymax`）指定每个面板的矩形区域。

## 用自定义矩形排布非对称面板 {#custom-rectangles}

为每个命名面板写一行矩形坐标，并在面板之间留出清晰的水平通道（这里为 `0.42` 至 `0.48`）供跨面板连带穿过。直接挂在 `ggchord_fusion()` 根上的 `geom_link_ribbon()` 会自动锚定序列 A 在弦图总览与共线性放大面板中共同的 `15–60 bp` 窗口，同时 `guides = "collect"` 统一汇总图例。

{{example:fusion-custom-panels}}

## 选择合适的 Fusion 布局助手 {#choosing-fusion-layout}

| 布局助手 | 适用场景 | 优势 |
| --- | --- | --- |
| `layout_fusion_grid()` | 规则网格（1×2、2×2、1×3） | 通过 `widths` / `heights` 快速调节比例 |
| `layout_fusion(areas)` | 非对称期刊版面、嵌图、L 形构图 | 精确控制每个面板的 `[0, 1]` 矩形边界 |
| `fusion_magnify_auto()` | 快速总览 → 局部放大 | 自动派生窗口子面板并生成桥接连带 |

> **数据与操作延伸阅读**：[测量与导出](output.md)、[来源、诊断与性能](diagnostics.md)。
