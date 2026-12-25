序列骨架与坐标轴构成了每一张弦图的定量框架。即使连带与基因配色再精致，一旦骨架形态选择不当或刻度文字挤作一团，读者也很难迅速核对精确的碱基位置。

`ggchord` 将骨架外观与坐标标尺清晰拆分为三层：**`geom_seq()`**（及其带方向箭头的快捷入口 **`geom_seq_arrow()`**）负责绘制分子轮廓，**`scale_seq_continuous()`** 负责定义刻度位置与数字格式，**`guide_seq_axis()`** 则决定哪些序列显示坐标轴、放在内侧还是外侧，以及刻度文字如何旋转排布。

## 选择骨架形态与沿弧方向标记 {#shapes}

`geom_seq()` 支持三种可见骨架形态（另提供 `shape = "none"`，用于在密集残基格底层仅保留坐标域而不画骨架线）：

- **`shape = "line"`**：利落的单线条骨架，粗细由 **`linewidth`** 控制（切记：`thickness` 仅适用于 `"band"` 与 `"double"`，不适用于 `"line"`）。
- **`shape = "band"`**：实心带状骨架，物理宽度（毫米）由 **`thickness`** 控制。
- **`shape = "double"`**：经典双线轨道，适合强调双链 DNA 分子，两线间距同样由 **`thickness`** 控制。

如果想在不把骨架加粗成色块的前提下提供清晰的方向提示，**`geom_seq_arrow()`** 会沿展示方向在末端画出闭合箭头，还支持通过 **`marker_count`** 沿弧均匀放置方向标记（或用 `marker_at` 指定 `0..1` 范围内的相对位置）。

四联图直观对比全部四种常用形态：

{{example:chord-backbone-shapes}}

实用选型原则很简单：在以圆内连带为主角的多基因组比较中，优先选用 `"line"` 或 `geom_seq_arrow()`；需要突出焦点序列或按支系着色时选用 `"band"`；强调双链核酸分子结构时选用 `"double"`。由于 `geom_seq_arrow(marker_count = 4)` 沿弧长等分放置标记，即使某条序列的末端箭头恰好靠近拥挤的接头位置，读者也能一眼看出坐标走向。

## 将坐标轴置于外侧、内侧或干净隐藏 {#axis-sides}

默认情况下，`scale_seq_continuous()` 沿每条弧线的正侧（外侧）绘制局部坐标标尺。在 `guide_seq_axis()` 中，**`side`** 接受标准法向方向：

- **`side = "positive"`**（标准弦图圆周外侧）：让刻度远离圆内交叉的连带区域。
- **`side = "negative"`**（面向圆心的内侧）：把宝贵的外围空间让给密集的基因标签或外置定量轨带。
- 在 `scale_seq_continuous()` 中设置 **`guide = "none"`**：当整张图仅用于宏观同源关系总览、不需要读取具体碱基刻度时，彻底隐藏全部刻度轴。

在同一对序列圆环上对照这三种设置：

{{example:chord-axis-sides}}

如果选择将刻度放在 `"negative"`（内侧），请留意不要让圆内连带端缘压住数字——为连带图层适当加上 `position_offset_ends()` 或 `gap`，就能让内侧刻度保持完全清晰。

## 控制刻度文字方向与千分位格式 {#axis-orientation}

当基因组长度达到数万甚至数百万 bp 时，如果所有刻度文字（如 `48,000`）都保持水平排布，弯曲较急的弧段上很快就会发生碰撞。搭配 `scale_seq_continuous(labels = scales::label_comma())` 为大数字添加千分位分隔符，再通过 `guide_seq_axis(orientation = ...)` 控制刻度文字相对骨架的旋转方式：

- **`"horizontal"`**：所有文字保持水平直立，最利于快速阅读，适合刻度较稀疏的场景。
- **`"parallel"`**：文字沿圆弧切线平行贴合，大幅减少向外凸出高度，方便外围紧凑排列。
- **`"perpendicular"`**：文字沿圆弧法线向外放射，能在短弧上塞下更多刻度而不互相遮挡。

在同样的 `48 kb` 与 `36 kb` 序列上并排对比三种方向：

{{example:chord-axis-orientation}}

还需留意，`guide_seq_axis()` 默认开启 `check.overlap = TRUE`：当内部刻度拥挤时，会自动隐藏冲突的中间标签，但**始终保留每条序列的首尾端点刻度与数值**，避免读者丢失真实全长边界。你还可以用 `breaks`、`minor_breaks` 和 `gap`（绝对 `grid::unit()` 物理间距）进一步精调刻度密度与离骨距离。

## 仅在焦点序列上显示并单独美化坐标轴 {#axis-subset}

当弦图以一条核心基因组为主、同时对比多条伙伴序列时，在每条伙伴上重复刻画数字往往徒增视觉噪音。在 `guide_seq_axis()` 中传入 **`sequences`** 即可仅针对指定序列绘制标尺，并可选传入局部 **`theme`** 突出该参考轴：

{{example:chord-axis-subset}}

上图中只有 `Focal` 带着醒目的赤陶色刻度标尺（`1, 25, 50, 75, 100`），瞬间将读者视线引导至核心坐标体系，同时完整保留 `Partner_1` 与 `Partner_2` 的真实比例长度。这里的局部 `theme` 只作用于被选中的坐标轴，不会影响全局主题或其他文字样式。

在涉及同一序列重复展示实例的场景（见下一节的显示窗口）中，`sequences` 还接受 `list(source = ..., instance = ...)`，便于精准只在某一份副本上绘制刻度轴（而不必重复传入 `seq_id`）。

## 出版级弧形坐标轴的四条实用准则 {#checklist}

好的坐标标尺应该在读者想核对精确位置时一目了然，同时保持克制安静、绝不抢夺同源连带和编码箭头的视觉焦点。以下四条经验在大多数科研弦图中都屡试不爽：

1. **刻度密度与物理弧长匹配：** 在 `160 mm` 宽幅图上，每条弧保持 `4–6` 个主刻度最为舒展。显式传入 `breaks` 向量或 `scales::breaks_pretty(n = 4)`，能避免短序列挤满五组数字，同时保证长基因组每隔固定距离都有参照地标。
2. **大坐标务必做数字格式化：** 当坐标超过 `10,000 bp` 时，加上 `labels = scales::label_comma()` 把 `48000` 显示为 `48,000`；若各基因组长度普遍在数十至数百 kb，改用 `scales::label_number(scale = 1e-3, suffix = " kb")` 可以大幅缩短文字宽度、显著减轻弯曲弧段的碰撞压力。
3. **局部圆弧保持无冗余默认标题：** 局部坐标轴默认省略 `"Position (bp)"` 标题（`name = waiver()`），避免冗余文字撞上圆环。只有当非默认单位（如蛋白残基 aa）需要特别提醒读者时，才显式指定 `name = "Position (aa)"`，并通过 `theme(ggchord.axis.text.offset = unit(2, "mm"))` 微调离骨间距。
4. **提前统筹刻度侧向与轨带/标签的空间分工：** 圆内连带较密时优先放 `side = "positive"`（外侧）；外围要布置基因引线标签或定量轨带时改放 `side = "negative"`（内侧）。如果内外空间都很紧张，不妨用 `guide_seq_axis(sequences = "Focal")` 只在核心参考上保留刻度标尺。

| 参数 | 所属函数 | 常用取值 / 单位 | 核心用途 |
| --- | --- | --- | --- |
| `shape` | `geom_seq()` | `"line"`、`"band"`、`"double"`、`"none"` | 选择单线、实心带、双线轨或隐藏骨架 |
| `linewidth` / `thickness` | `geom_seq()` | 线宽 / 物理毫米 `mm` | `linewidth` 用于 `"line"`；`thickness` 用于 `"band"` 与 `"double"` |
| `marker_count` / `marker_at` | `geom_seq_arrow()` | 正整数个数 / `0..1` 相对位置向量 | 在长弧段沿线均匀添加方向标记 |
| `breaks`、`labels` | `scale_seq_continuous()` | 数值向量、函数或命名列表 | 控制主刻度位置与千分位/kb 格式化 |
| `coordinates` | `scale_seq_continuous()` | `"local"` / `"source"` | 决定刻度显示窗口局部坐标还是原始参考坐标 |
| `side` | `guide_seq_axis()` | `"positive"` / `"negative"` | 将坐标轴置于圆弧外侧或内侧 |
| `orientation` | `guide_seq_axis()` | `"auto"`、`"parallel"`、`"perpendicular"`、`"horizontal"` | 控制刻度文字沿弧线的旋转方向 |
| `sequences` | `guide_seq_axis()` | `seq_id` 向量或 `list(source, instance)` | 仅在选中的焦点参考或实例上显示刻度 |
| `check.overlap` | `guide_seq_axis()` | `TRUE`（默认）/ `FALSE` | 自动隐藏拥挤的中间刻度，同时永远保留首尾端点 |
| `gap` | `guide_seq_axis()` | 非负绝对 `grid::unit()` | 设定坐标轴线与骨架之间的物理净距 |
| `theme` | `guide_seq_axis()` | `ggplot2::theme()` 元素 | 仅对选中标尺定制轴线、刻度与文字样式 |

## 骨架宽度、刻度间距与画布自适应的协作关系 {#fit-interaction}

在环形画布上，序列骨架与坐标标尺其实运行在**两套不同的单位体系**中：序列弧长会随面板半径等比缩放，而 `thickness`、`linewidth`、刻度线长和 `guide_seq_axis(gap = ...)` 则始终保持**固定物理毫米**。理清这一差异可以避免缩小导出尺寸时的两个常见意外：

- **缩小整张图会让固定宽度的骨架显得更粗：** 在 `180 mm` 双栏宽幅图上显得轻盈精致的 `3 mm` `"band"` 骨架，缩到 `90 mm` 单栏面板时视觉占比会直接翻倍。准备紧凑子图时，建议顺手将 `thickness` 调至 `1.5–2 mm`、将 `gap` 收至 `1–1.5 mm`。
- **外置刻度应配合 `coord_chord(fit = "labels")` 或 `clip = "off"`：** 当 `guide_seq_axis(side = "positive")` 在圆外排布 `48,000` 这类横向长数字时，仅按骨架半径计算边界很容易裁切掉最外侧的数字。改用 `coord_chord(fit = "labels")` 后，坐标系会自动测量刻度与标签的真实文字框，让整圈标尺稳稳落在画布留白内，无需手工盲调 `xlim`/`ylim`。
- **让 `"band"` 边缘与圆内连带清晰分层：** 连带默认锚定在序列骨架的内缘（配合 `position_offset_ends()` 可继续向内或向外让位）。为实心 `"band"` 加上一圈纤细深色描边（`colour = "grey25"`、`linewidth = 0.25`），能确保浅色支系色带和淡色连带接触时依然边界利落、互不融色。

## 当刻度依然拥挤或碰擦时的快速调整 {#troubleshooting}

如果两条相邻序列的首尾端点数字（`1` 与 `L`）在窄间隙两侧快要挨在一起，优先把 `layout_sequences(gap = ...)` 略微放宽 `4°–8°`，不要把字号硬压到不可读的 `< 7 pt` 尺寸。在混合半径圆环中，如果外侧弧的放射刻度侵入了相邻区域的标签空间，只需把 `orientation` 从 `"perpendicular"` 切到 `"parallel"`，就能把径向凸出高度压缩将近一半，立刻腾出干净的呼吸带。

最后，当图形使用蛋白残基或兆碱基（Mb）坐标时，请让刻度单位对读者保持完全透明：搭配 `scale_seq_continuous(labels = scales::label_number(scale = 1e-6, suffix = " Mb"))` 并配合简短图注或显式轴标题 `name`，使读者一眼区分碱基对、kb、Mb 与氨基酸残基。
