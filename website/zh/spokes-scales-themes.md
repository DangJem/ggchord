一张正式发表的辐条图常常需要在同一张画布上**同时表达三种截然不同的填充语义**：同源连带上的连续 BLAST 一致性、CDS 箭头上的离散 `+`/`-` 链颜色，以及外挂定量轨带里的数值柱状高度。在普通 `ggplot2` 里，全局唯一的 `scale_fill_*()` 会在三层之间直接冲突报错。**`scale_for()`** 能把每一条标度精准隔离到它专属的图层或轨带，而 **`theme_ggchord_*()`** 则为整张放射画布提供协调一致的非数据外观预设。

## 用 `scale_for()` 干净隔离三套并存标度 {#scoped-scales}

下面这张三辐星图同时叠加了**同源连带**（`id = "hits"`，连续 `identity_pct`）、**按链着色的 CDS 箭头**（`id = "genes"`，离散 `strand`）与**外挂深度柱状轨带**（`track = "depth"`，固定蓝灰填充并拥有独立的数值 `y` 轴（范围从 `0` 至 `10`））：

{{example:spokes-scoped-scales}}

逐一核对保障这三层互不打架的三份绑定契约：

1. **连带独占连续 `identity_pct` 标度：** `scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits")` 只作用于 `geom_link_ribbon(id = "hits")`，独立生成从深蓝（`50%`）到亮黄（`100%`）的分段一致性图例。
2. **基因独占离散 `strand` 标度：** `scale_for(scale_fill_strand(name = "Strand"), layers = "genes")` 将 `+`/`-` 配色严格锁在 `geom_gene(id = "genes")` 层内，让连续与离散两份 `fill` 图例并排共存、毫无冲突。
3. **轨带独占数值 `y` 轴：** `scale_for(scale_y_continuous("Depth", limits = c(0, 10)), tracks = "depth")` 把外挂柱状高度限定在该轨带内，绝不干扰主序列的 `1..L` 标尺或其他轨带。

牢记 `ggchord` 贯穿全包的标度优先级法则：**适用的局部 `scale_for()` 始终优先于用户全局 `scale_*()`，两者均优先于系统预设或自动推断标度**。日后若再新增第二条使用填充映射的离散轨带（例如 `track = "class"`），切记在 `scale_for()` 中写明 `layers = NULL, tracks = "class"`，防止轨带标度意外波及 `"hits"` 或 `"genes"`。

## 对比三套内置 `theme_ggchord_*()` 主题预设 {#themes}

与 `ggplot2` 职责分工完全一致，主题**只控制非数据外观**——画布底色、字体排版、图例间距、刻度线颜色与标题粗细——绝不改动任何坐标位置、连带多边形或科学配色映射。下面在同一张辐条图上并排比较 **`theme_ggchord_minimal()`**、**`theme_ggchord_publication()`** 与 **`theme_ggchord_dark()`**：

{{example:spokes-themes-compare}}

根据你的实际展示场景选用合适预设：

- **`theme_ggchord_minimal()`（左图）：** 去除多余外框和重墨迹背景，最适合简洁幻灯片、探索性分析报告，以及高密度 `ggchord_fusion()` 多面板拼图——极简背景能把全部注意力留给连带与刻度本身。
- **`theme_ggchord_publication()`（中图）：** 提供均衡的字体层级、清晰的印刷对比度与克制的图例留白，专为期刊 PDF 与 SVG 投稿打磨（`case-radial.R` 正是以 `theme_ggchord_publication(base_size = 11)` 为基底，再微调柔和的 `#FFFCF5` 暖纸底色与底部图例）。
- **`theme_ggchord_dark()`（右图）：** 切换为深石板灰底色配高对比浅色文字，在深色主题报告或学术汇报大屏上配合蓝黄高一致性色带格外醒目。不过深色底会压暗默认的深灰骨架线，正式使用时建议顺手将骨架 `colour` 提亮（例如 `"grey85"`）。

## 在预设之上叠加克制的 `theme()` 微调 {#polish}

需要为特定期刊栏宽（例如 `180 mm × 150 mm`）做最终精修时，只需在 `theme_ggchord_publication()` 之后追加少量目标明确的 `theme()` 项，而不要在每份日常脚本里堆砌一大段冗余修饰代码：

| 常见排版需求 | 精简 `theme()` 调整 | 相比改图层参数的优势 |
| --- | --- | --- |
| 底部横排色条腾出左右宽度 | `legend.position = "bottom"`、`legend.box = "vertical"` | 为 3 点与 9 点方向长序列名释放横向留白 |
| 多图例紧凑对齐 | `legend.key.width = unit(11, "mm")`、`legend.spacing.y = unit(2, "mm")` | 让离散 `Strand` 图例与 `Sequence` 整齐并列 |
| 为四角标签留一点安全缓冲 | `plot.margin = margin(10, 14, 10, 14)` | 保障 PDF/PNG/SVG 各设备均不切到粗箭尖 |
| 海报或专题图柔和底纸色 | `plot.background = element_rect(fill = "#FFFCF5", colour = NA)` | 降低刺眼纯白对比，同时保证印刷干净 |

同时请记住四基因组旗舰脚本 `case-radial.R` 示范的 `ggplot2` 分工原则：**控制连续色条的物理长度与非均匀分档属于 `guides(fill = guide_coloursteps(direction = "horizontal", even.steps = FALSE, show.limits = TRUE, ...))`**，绝不要混入 `geom_link_ribbon()`。对于经 `scale_for()` 隔离的离散图例，把 `guide = guide_legend(nrow = 1, order = 1)` 直接写在该标度内即可跨会话稳定固定图例顺序。

## 为什么克制的墨迹层级胜过堆砌彩虹配色 {#hierarchy}

许多新手画出的第一张辐条图往往陷入“全员抢戏”的视觉疲劳：高饱和度的亮色骨架与浓艳的同源连带、刺眼的基因箭头和喧嚣的轨带柱条同时争抢眼球。建议在真实科研图上严格执行**三层墨迹预算**：

1. **第一层（核心证据 —— 最高对比度）：** 把最鲜明的色彩对比留给同源连带（`fill = identity_pct` 配适中 `alpha = 0.45–0.55`）或需要重点强调的核心基因。
2. **第二层（结构上下文 —— 柔和中间调）：** 骨架线条采用沉稳深灰（`"grey30"`）或低饱和度谱系色（`linewidth = 1.0–1.2`），既清晰勾勒轮廓又绝不压过连带。
3. **第三层（辅助脚手架 —— 最轻视觉权重）：** 刻度线、折线引线（`segment_linewidth = 0.23`）以及底带区段（`alpha = 0.18–0.22`）全部压轻压淡，让读者久看也不觉眼花。

## 标度冲突与深色主题可见性排查 {#scales-troubleshoot}

- **报错 `Discrete value supplied to continuous scale`（或相反）：** 两个图层共用 `fill` 却未隔离作用域。请分别为图层赋予 `id`（`"hits"`、`"genes"`），并用 `scale_for(..., layers = ...)` 包裹各自标度。
- **轨带 `fill` 标度意外改变了 `geom_gene()` 箭头颜色：** 针对轨带调用 `scale_for()` 时务必写明 **`layers = NULL, tracks = "<track_id>"`**，避免波及主图序列与注释层。
- **深色主题 `theme_ggchord_dark()` 下黑色骨架几乎看不见：** 在 `geom_seq_arrow()` 上显式把线条颜色调亮为 `colour = "grey85"`，同时检查 `geom_gene_label()` 引线颜色。
- **全局 `theme(axis.line = ...)` 无法只修改单条焦点辐条：** 全局 `theme()` 作用于所有轴；定向高亮单轴请改用 `3.4.4` 介绍的 `guide_seq_axis(sequences = "Focal", theme = theme(...))`，且元素名仅限 `axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text` 与 `axis.title`。

## 为辐条图选用色盲友好且耐黑白打印的配色方案 {#accessibility}

比较基因组图经常同时叠加连续一致性渐变、离散 `+`/`-` 基因箭头以及多条序列骨架色；如果随意挑选高饱和红绿配对，色盲读者或黑白打印版就会瞬间彻底失效。内置的 **`scale_fill_identity_pct()`** 基于 Viridis 感知均匀理念设计，由深蓝过渡至翠绿再至亮黄，哪怕转成灰度印刷依然保持清晰的明暗层次。叠加离散序列色时建议优先使用低饱和的 `scale_colour_sequence()`；一旦图面需要区分两类结构语义（如相邻连接 `neighbour` 与跨辐条连接 `across`），更应像四基因组旗舰案例那样补充一个**非色彩冗余通道**——例如 `linetype`（`solid` 对 `dashed`）或 `shape`——确保所有读者都能零障碍准确读图。

## 作用域标度在 `ggchord_fusion()` 多面板对比中的配合技巧 {#fusion-scales}

本章多次使用 `ggchord_fusion()` 将多张辐条图并排对比（如不同 `start_angle`、`inner_radius`、`curvature` 与 `theme_ggchord_*()` 预设）。切记**拼图里的每个子面板依然是各自独立的 `ggplot` / `ggchord` 对象，完全独立保有自己的 `scale_for()` 作用域**。制作三列并排对比条时，可在非主面板里用 `scale_fill_identity_pct(guide = "none")` 隐藏重复色条以腾出宝贵宽度，让 `layout_fusion_grid(ncol = 3)` 保持清爽紧凑。此外务必留意 `base_size` 的视觉缩放比例：针对单张 `160 mm` 图精调的 `base_size = 11` 放进三栏拼图后会显得偏小，导出时记得留足物理画布宽度（`9–12 in`）或适当调高 `base_size`，保证每个刻度与图例标题都清晰易读。

## 精确掌控多图例排列顺序与物理图例块尺寸 {#legend-order}

当一张辐条图同时带有两到三个独立图例——例如连带的 **`Identity (%)`**、CDS 箭头的 **`Strand`** 与骨架箭头的 **`Sequence`**——如果不加显式控制，`ggplot2` 会按默认字母序或图层登记顺序随意堆叠。更专业的做法是在离散 `scale_for()` 内直接传入 `guide = guide_legend(nrow = 1, order = 1)`（正如 `case-radial.R` 那样，将 `Strand` 固定为 `order = 1`，`Sequence` 固定为 `order = 2`，再借助 `theme(legend.box = "vertical")` 让宽幅横向 **`Identity (%)`** 色条稳稳托在底部）。将离散图例块的 `legend.key.width`（`11–12 mm`）与 `legend.key.height`（`7–8 mm`）保持统一，即可确保 PDF、SVG 与 PNG 三端输出整齐划一。

## 避免 `scale_colour_sequence()` 与其他描边图层冲突 {#seq-colour-conflicts}

同时使用骨架颜色、基因箭头和单点连线（`geom_link_line()`）时，别忘了全局 **`scale_colour_sequence()`** 会接管所有未隔离的 `colour` 映射。实际工作中，最省心的正交分工是：**让 `colour` 专职服务骨架序列身份（`geom_seq_arrow(aes(colour = seq_id))`），让 `fill` 专职服务数据驱动的连带与基因箭头（配合 `scale_for(..., layers = "hits")` 与 `scale_for(..., layers = "genes")`）**。这样就能通过 `scale_for()` 与 `fill` 保持每条通道彻底正交清晰。

最后只需花十秒钟，同时在**全彩模式**与**灰度预览**下复核一次成图，就能立即确认整张辐条图仅凭明暗对比度也足以清晰传递全部科学层级，即使在黑白印刷或色觉受限场景下同样一目了然。
