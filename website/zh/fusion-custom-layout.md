`layout_fusion_grid()` 适合规则的行列网格，但正式期刊主图很少由等大的方格构成——常见做法是在左侧放一幅高耸的正方形弦图或圆图总览，右侧则铺开一条宽幅横向的共线性局部放大图。**`layout_fusion()`** 允许你直接以归一化画布坐标（`xmin`、`xmax`、`ymin`、`ymax`）精确摆布每一个面板。

## 用非等分 `layout_fusion()` 矩形排布多面板 {#custom-rectangles}

构造一张每行对应一个命名面板的小数据框，以 `[0, 1]` 画布单位声明 `panel`、`xmin`、`xmax`、`ymin` 与 `ymax`，再传入 `layout_fusion()`。在矩形之间预留清晰的空白通道（如横向 `0.43` 到 `0.47`），为跨面板连接带留出舒展空间。

随后直接在 `ggchord_fusion()` 对象上叠加 **`geom_link_ribbon()`**，在常规 `seq_id/start/end` 之外补充 `panel_path` 与 `panel_path2`。由于 `ggchord` 在全基因组弦图与 11–21 kb 共线性局部窗口（`layout_sequences(windows = ...)`）内部始终保留真实生物学坐标，跨面板连接带会自动精准挂接到两端对应的同源区间，再配合 `guides = "collect"` 将图例整洁收拢于组合图下方。

{{example:fusion-custom-panels}}

## 在 `layout_fusion_grid()`、`layout_fusion()` 与 `fusion_magnify_auto()` 之间做选择 {#choosing-fusion-layout}

| 布局辅助函数 | 最适用场景 | 核心优势 |
| --- | --- | --- |
| `layout_fusion_grid(ncol, nrow, widths, heights)` | 均衡多面板对照（如 2×2、1×3） | 无需手算坐标；快速微调宽高比例 |
| `layout_fusion(areas)` | 非对称期刊主图、画中画插图、L 型版面 | 对每个面板矩形实现 `[0, 1]` 级精确定位 |
| `fusion_magnify_auto()` | 快速构建“总览 → 局部放大”钻取视图 | 根据单一源区间自动派生裁剪子图与桥接连带 |

> **数据与操作延伸阅读：** 精确物理导出尺寸控制见[输出尺寸与文件导出](output.md)，布局阶段诊断见[检查图形与诊断](diagnostics.md)。
