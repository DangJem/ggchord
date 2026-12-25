大多数多面板科研图形都遵循规整的行列蓝图：左侧一张总览图跨越右侧两行叠放的细节轨带，顶部一张宽幅横条下接两张窄幅插图，或是带有精确间距的均衡矩阵。`layout_fusion_grid()` 让你无需手动计算 `[0, 1]` 矩形边界就能直接表达这些蓝图。它会在渲染启动前严格校验矩阵单元格、权重向量、网格维度与物理间距，确保每张已注册面板都在组合画布内占据一个合法矩形。

## 理解 `design` 字符矩阵 {#design-matrix}

与类似 `"AB\nAC"` 的字符串拼接语法不同，`layout_fusion_grid()` 要求 `design` 必须是**非空的 R 字符矩阵**，且其中每个非缺失元素都精确对应 `ggchord_fusion()` 注册的面板 ID。需要使用空白槽位时填入 `NA_character_`。每个唯一面板 ID 必须占据**单个连续矩形**——L 形或断开的布局会立即报错，因为图形视口无法落在非矩形遮罩内。

在下方示例中，弦图总览 `"ov"` 跨越左列全部两行，而 `"top"` 与 `"bot"` 整齐叠放在右列。指定 `byrow = TRUE` 可以让矩阵声明的阅读顺序与最终成图一样从左到右、从上到下。

{{example:fusion-grid-design}}

由于 `layout_fusion_grid()` 会检查 `setequal(ids, design[!is.na(design)])`，如果漏掉 `panels` 中的某张面板、拼错面板名或引用了未知 ID，函数会立即停止并列出精确的 `missing` 与 `unknown` 集合。如果同时向函数传入 `design` 和 `nrow` 或 `ncol`，两者必须与 `nrow(design)`、`ncol(design)` 严格一致。空白单元格不接受空字符串 `""`，务必显式使用 `NA_character_`。

## 使用 `widths` 与 `heights` 分配行列权重 {#weights}

等宽分列往往会把过多横向空间浪费在接近正方形的环形总览上，同时挤压需要宽阔标尺的线性共线性轨带。`widths` 与 `heights` 接受正有限数值权重向量，长度要么为 `1`（在所有列或行间等比复用），要么严格等于 `ncol(design)` 或 `nrow(design)`。在内部，`ggchord_fusion_grid_areas()` 会先从画布尺寸中扣除所有物理间距，再按权重总和归一化分配剩余空间，因此 `widths = c(2, 1)` 与 `widths = c(4, 2)` 得到的列宽比例完全相同。

添加 `gap = 6` 会在相邻行列之间插入 6 mm 的绝对物理间距（既可传入以毫米为单位的纯数值，也可传入绝对 `grid::unit()`，如 `unit(6, "mm")`）。留意下图中 `NA_character_` 让右下槽位保持留白，`"a"` 获得了 `"b"` 两倍的横向宽度，而 `"c"` 获得了第一行 1.4 倍的纵向高度。淡色半透明的面板底色让精确的单元格边界一目了然，非常便于布局核验。

{{example:fusion-grid-weights-gap}}

正因为 `gap` 按物理毫米而非画布相对比例度量，同一张图以 12 英寸宽导出时仍会保持准确的 6 mm 间隙，不会等比膨胀出过宽空白。反之，若设置的间距大到 `(n - 1) * gap` 超过可用画布，函数会明确报错（`gaps exceed the available canvas`），而不会把面板压成负宽度。

## 使用 `nrow` 与 `ncol` 自动排布 {#auto-grid}

当所有面板只需均等槽位时，可以省略 `design`，只传 `nrow`、`ncol` 或全部留空：

| 调用方式 | 对 3 张面板（`a`、`b`、`c`）的行为 |
| --- | --- |
| `layout_fusion_grid()` | 自动取 `ncol = ceiling(sqrt(n))`（`2 × 2` 网格；右下角保持 `NA_character_`） |
| `layout_fusion_grid(ncol = 3)` | 单行横向排列（`1 × 3`） |
| `layout_fusion_grid(nrow = 3)` | 单列纵向堆叠（`3 × 1`） |
| `layout_fusion_grid(ncol = 2, widths = c(1.2, 1))` | 不等宽两列；第三张面板落到第二行左侧 |

自动模式严格按 `ggchord_fusion()` 中列表的顺序逐行填充。若同时指定了 `nrow` 与 `ncol` 且乘积小于面板总数，会立即抛出 `the grid has fewer cells than views` 错误。

## 通过 `+` 清晰替换已有布局 {#replace}

`ggchord_fusion()` 在 `layout = NULL` 时会创建默认自动网格。在调用中直接传入 `ggchord_fusion(panels, layout = ...)` 与后续通过 `+ layout_fusion_grid(...)` 添加效果完全一致；再次添加新的布局会直接替换旧布局，而不是嵌套出双层网格。因此，探索阶段可以把基础多面板对象保存为一个变量，随时在 `ncol = 1` 纵向堆叠与 `ncol = 2` 并排对比之间切换，而无需重建任何子图。

## 为跨面板连带预留间距与纵横比 {#gutter-tuning}

当 `geom_link_ribbon()` 或 `fusion_magnify_manual()` 跨越相邻网格单元时，`gap` 决定了贝塞尔曲线控制臂与虚线放大指示线的物理走廊宽度。间距过窄（如 `gap = 0` 或 `1 mm`）会迫使曲线急弯并压过刻度标签或面板标题；把 `gap` 放宽到 `6–10 mm` 既能给连带足够的呼吸空间，又能让面板在视觉上保持紧密成组。对于环形视图（`coord_chord()`、`coord_circular()`、`coord_spokes()`），应结合 `ggsave()` 的整体导出 `width` 与 `height` 同步微调 `widths` 与 `heights`，尽量让单元格保持接近正方形。如果某个单元格相比内部序列几何仍显得留白过多，应调整该子图自身的 `panel.margin` 或 `plot.margin`，而不是强行扭曲整张画布的宽高比。

## 参数速查与常见校验错误 {#reference}

`layout_fusion_grid()` 的每个参数都会在声明时执行严格校验：

| 参数 | 默认值 | 校验规则 |
| --- | --- | --- |
| `design` | `NULL` | 非空字符矩阵；`NA_character_` 标记留白；每个 ID 必须构成单个矩形 |
| `widths` | `1` | 正有限数值向量，长度为 `1` 或 `ncol` |
| `heights` | `1` | 正有限数值向量，长度为 `1` 或 `nrow` |
| `nrow`、`ncol` | `NULL` | 正整数标量；若同时提供 `design` 则必须维度一致 |
| `gap` | `0` | 单个非负绝对距离，单位为 mm 或绝对 `grid::unit()` |

早期最常见的两个错误是：一是把类似 `"ab\nc#"` 的字符串拼贴写法传给矩阵参数，而不是 `matrix(c("a", "b", "c", NA_character_), nrow = 2, byrow = TRUE)`；二是给 `gap` 传入相对单位如 `unit(0.05, "npc")` 而非绝对毫米距离。在声明处按规则修正即可；需要任意定位、物理 `mm`/`in` 边界或故意叠置画中画插图时，请切换至 `layout_fusion()`。


## 网格分配之前如何预留画布物理空间 {#budget}

初学者常有一个疑惑：为什么 `widths = c(2, 1)` 并不是按整张保存出来的 PNG 宽度来切的？原因在于 `ggchord_fusion_grid_areas()` 计算任何矩形之前，`ggchord_build_fusion_core()` 会先按真实物理毫米执行两轮空间预留：

1. **根级图形装饰（`ggchord_fusion_decoration()`）**：根级声明的所有 `labs(title = ..., subtitle = ..., caption = ..., tag = ...)` 与 `theme(plot.margin = ...)` 会先从设备四边扣除其原生 gtable 所需的精确宽高。
2. **外侧图例预算（`ggchord_fusion_guide_budget()`）**：每个启用的收集图例框（`left`、`right`、`top`、`bottom`）都会减去自身实测宽高并额外留出 `4 mm` 呼吸间隙（`widths <- ifelse(sizes > 0, sizes + 4, 0)`）。

只有扣除后剩余的内部矩形（`area`）才会交给 `ggchord_fusion_grid_areas()` 按 `gap`、`widths` 与 `heights` 进行切分。这一顺序保证了收集后的图例与根标题绝不会挤压或遮盖任何网格列——但也解释了为什么在较矮的横幅图右侧塞入一个过高竖排图例会让所有网格面板显得局促。将较宽的图例移到 `legend.position = "bottom"`（搭配 `guide_legend(nrow = 1)` 或 `nrow = 2`），往往能同时为环形总览与共线性轨带腾出宝贵空间。

## 常见基因组组合图的成熟网格蓝图 {#blueprints}

直接复用下面几组经过验证的 `design` 矩阵，可以大幅加快发表级多面板排版：

| 图形原型 | 推荐 `design` 写法（`byrow = TRUE`） | 建议权重与 `gap` |
| --- | --- | --- |
| 总览 + 叠放基因/GC 轨带 | `matrix(c("ov", "genes", "ov", "gc"), nrow = 2, byrow = TRUE)` | `widths = c(1.1, 1.4)`、`heights = c(1.2, 0.8)`、`gap = 6` |
| 宽幅全长图 + 2 个局部放大 | `matrix(c("full", "full", "z1", "z2"), nrow = 2, byrow = TRUE)` | `widths = c(1, 1)`、`heights = c(0.9, 1.1)`、`gap = 6` |
| 点阵图 + 顶部与右侧边缘轨带 | `matrix(c("top", NA_character_, "dot", "right"), nrow = 2, byrow = TRUE)` | `widths = c(3, 1)`、`heights = c(1, 3)`、`gap = 2` |
| 三视角总览条 + 宽幅细节图 | `matrix(c("chord", "sankey", "spokes", "detail", "detail", "detail"), nrow = 2, byrow = TRUE)` | `widths = c(1, 1.15, 1)`、`heights = c(1, 1.1)`、`gap = 6` |

## 快速定位网格校验错误 {#grid-errors}

`layout_fusion_grid()` 的每条报错信息都直指具体问题：
- **`design must be a nonempty character matrix`**：把类似 `"AB\nCD"` 的字符串写法替换为 `matrix(c("A", "B", "C", "D"), nrow = 2, byrow = TRUE)`。
- **`panel 'x' must occupy a rectangle`**：检查 `"x"` 出现的所有单元格是否围成完整的实心矩形，不能缺角或呈 L 形。
- **`weights must match the grid dimensions`**：核对 `length(widths)` 是否为 `1` 或 `ncol(design)`，`length(heights)` 是否为 `1` 或 `nrow(design)`。
- **`design must allocate exactly the registered views`**：对照报错列出的 `missing:` 与 `unknown:` 集合核查 `ggchord_fusion()` 的 `names(panels)`。
- **`gaps exceed the available canvas`**：适当减小毫米 `gap`，或增大图形设备的导出 `width` / `height` 后重试。

最后记住，`ggchord_fusion_grid_areas()` 在底层会把所有校验通过的矩阵槽位直接转化为归一化 `[0, 1]` 的 `layout_fusion()` 规范。因此用 `layout_fusion_grid()` 与手算矩形在渲染性能上毫无差异——只要图面遵循行列对齐就优先用 `layout_fusion_grid()`，确需不对称重叠或固定 `mm`/`in` 印刷坐标时再切到 `layout_fusion()`。


## 跨导出宽高比复核网格视觉均衡 {#aspect-balance}

一套在 `8 × 6 in` 交互预览窗格里显得匀称舒适的 `design` 矩阵，一旦导出到 `16 × 7 in` 的宽屏幻灯片，往往会把线性行拉伸得过高，或把本该舒展的弦图挤成狭窄竖格。在不同宽高比之间迁移网格组合时，应优先直接微调 `widths`、`heights` 与 `gap`，而不要在子图内部强塞无意义的空白边距，因为 `ggchord_fusion_grid_areas()` 会严格按新画布尺寸等比重新分配每个矩形视口。对于同时包含方形圆图与扁平共线性轨带的混合组合，定稿前请同步核对 PNG 与 PDF 成图，确保圆弧居中舒展、坐标轴标题与四周面板边框之间保持舒适间隙。
