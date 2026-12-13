轨道数值轴的配置见[标度作用域与隐式目标](scale-scope.md)。

图例说明颜色、线条、形状、大小或字符代表哪些数据值。**标度**为数据分配视觉值并选出断点，**图例（guide）**把断点呈现给读者，**图例键**是断点旁的图符。可以先查[图例类型](#guide-types)，再用[图例键图谱](#key-atlas)对照 ggchord 内置七种角色的全部组合。多面板图的处理见 [Fusion 图例](#fusion-guides)。

## 图层为什么会出现在图例里？ {#participation}

示例有两条参考序列 A（100 bp）和 B（80 bp），每条各有一条基因。骨架将 `colour` 映射到 `seq_id`。基因层使用固定的深色填充，图例选项采用默认的 `show.legend = NA`，所以 A、B 两个图例键只显示骨架。

{{step:legend-layer-participation:fixed}}

在固定样式的基因层设置 `show.legend = TRUE`，便可让它参与已有的参考序列图例。本例的两个骨架键各多出一支深色箭头，箭头的固定填色没有为标度训练提供数据。设置 `show.legend = FALSE` 可隐藏该层的图例图符，也可以用 `c(fill = FALSE)` 等具名设置控制某个视觉属性的参与。

{{step:legend-layer-participation:forced}}

图例参与按图层和断点分别判断。通常一个图层只在自己含有的类别里绘制图符。如果另一图层含有某个类别，或者标度用 `drop = FALSE` 保留未出现的因子水平，图例仍能列出这个类别。若要让本层在没有对应数据行时也为保留的类别绘制图符，可显式开启本层的图例参与。如果所有图层都只用了固定样式，先映射一个数据变量来训练标度，才能得到相应的图例。

## 图层什么时候共用一个键？ {#combined-keys}

现在把基因的 `fill` 也映射到 `seq_id`。这里的 `colour` 和 `fill` 使用兼容的离散标度，训练所得的类别和顺序一致。ggchord 在每个参考序列的键里一起绘制骨架和箭头。每个键对应一个类别，键中图符的排布帮助读者认出主图里的图形。

{{step:legend-layer-participation:shared}}

判断图层能否组合时，要一起看映射、断点和图例设置。不同数据列的显示标签即使恰好相同，仍可能需要分开绘制图符或使用不同图例。要表达另一个变量，可以为它选用合适的标度和标题。本例保留骨架颜色对参考序列的区分，再用指向基因层的 [`scale_for()`](../../man/scale_for.Rd) 让箭头填色区分链向。

{{example:legend-layer-participation}}

### 共用图例、合画一个键与分开显示 {#combination-rules}

| 映射与标度的安排 | 可看到的结果 |
| --- | --- |
| 多层训练同一个离散标度，包括用 `aesthetics = c("colour", "fill")` 管理两个属性的标度 | 参与的内置图符可合画在同一断点的键里。每一层按自己的图例参与条件绘制。 |
| 颜色和填色有各自的离散标度，又直接映射到同一列 | 相容的图例可合并，并将图符合画在一个键里。需核对图例标题、原始断点和顺序、显示标签、布局及双方都设置的 `override.aes` 项。显式分域的标度也可以满足这些条件。 |
| 不同变量恰好有相同的显示标签 | 显示标签相同不足以判定图符可以合画。若原生图例仍合并，ggchord 可在同一个键内分开布置图符。给不同变量各取一个图例标题，有助于读者区分它们的含义。 |
| 同一个视觉属性在不同层里表达不同含义 | 用 [`scale_for()`](../../man/scale_for.Rd) 为指定图层设置独立标度和清楚的标题。共享作用域在选中的层上共同训练；`by = "layer"` 让每个选中图层各自训练。 |
| 两个参与层绘出相同的图符 | 图符角色相同、来自同一个标度且绘制结果等价时，可在同一个键里去重。轮廓、样式或标度来源不同的图符可以各自保留。 |
| 原生几何或指定了 `key_glyph` 的图层参加组合 | 这部分图符由自己的绘制函数处理。同一图例键可以在各自的位置画出原生图符和 ggchord 图符。 |

## 图例类型 {#guide-types}

| 希望读者读出的值 | 图例 | 从图符读到的信息 |
| --- | --- | --- |
| 离散类别，或从数值标度中选出的断点 | `guide_legend()` | 每个键显示一个图符，可以表达颜色、填色、形状、线型、线宽、大小、透明度或这些属性的组合。 |
| 连续颜色或填色 | `guide_colourbar()` | 用渐变和数值刻度表达连续标度。 |
| 按数值区间分级的颜色或填色 | `guide_coloursteps()` | 颜色在区间边界处变化。设置 `even.steps = FALSE`，各级会按标度中区间的宽度成比例显示。 |
| 按区间分级的其他属性，例如点的大小 | `guide_bins()` | 各图符代表相应区间，刻度标出边界。配合分级标度使用。 |
| 跟图例一起显示的手动图形 | `guide_custom()` | 将一个 `grid` 图形对象放在其他图例附近，无需用标度训练它。 |
| 无需图例的视觉映射 | `guide_none()` 或 `guide = "none"` | 隐藏该图例，标度仍为主图分配视觉值。 |

用 [`guide_seq_axis()`](../../man/guide_seq_axis.Rd) 设置序列坐标轴。定量轨道在数值标度中用 `guide_axis()` 设置轴样式，再用 [`layout_track()`](../../man/layout_track.Rd) 指定轴所在的端点。原生选项见 [ggplot2 指南索引](https://ggplot2.tidyverse.org/reference/#guides)。

### 对照连续色条、分级大小与数值线键 {#numeric-guides}

参考序列 A 上有三个信号值。特征填色沿连续渐变取值，色条上的 0、5 和 10 标出数值位置。

{{step:legend-guide-types:gradient}}

把同一信号映射到点的大小，用 3 和 7 划分区间。每种点的大小对应一个区间，刻度标在相邻图符之间。

{{step:legend-guide-types:binned}}

点连接和点阵图线段都可把 `identity_pct` 映射到线色。`guide_legend()` 在选定的数值处绘制带颜色的线键。要让 ggchord 传统配色自动使用线键，可以用 [`scales_ggchord()`](../../man/scales_ggchord.Rd) 并指定 `roles = "link_pident"`。直接使用 [`scale_colour_link_pident()`](../../man/scale_colour_ggchord.Rd) 时，传 `guide = guide_legend()` 可得到线键，也可以沿用该标度的连续色条。

{{example:legend-guide-types}}

### ggchord 常见图例的读法 {#domain-keys}

| 映射的数据 | 图例键与读法 |
| --- | --- |
| 参考序列和特征类型 | 按类别辨认序列或对象。[`scale_colour_sequence()`](../../man/scale_colour_sequence.Rd) 和 [`scale_fill_feature_type()`](../../man/scale_fill_feature_type.Rd) 提供配色。映射 [`shape_feature()`](../../man/shape_feature.Rd) 规格还可以让不同类别使用不同的注释轮廓。 |
| 链向 | [`scale_fill_strand()`](../../man/scale_fill_strand.Rd) 提供链向配色。基因的图例键也可以用箭头方向表达映射的链向。 |
| 连带的百分比一致性 | [`scale_fill_pident()`](../../man/scale_fill_pident.Rd) 使用等比例的分级色条，默认以 0、50、80、90、95 和 100% 为界。每种填色对应一个区间，接近 100% 的短色块对应更窄的区间。 |
| 位点或切口形状 | 位点键可画短线、圆、菱形、方块或棒棒糖。分链切口键画出两条链的标记。图符用于辨认样式，具体位置和切口边界可在主图及数据中查到。 |
| 残基或比对字符 | 色块键用填色辨认类别。若字符映射到颜色或填色，文字键和带文字的色块键可标出断点对应的字符。[`scale_fill_residue()`](../../man/scale_fill_residue.Rd) 提供可显式指定的字母表配色。 |
| 轨道数值与点阵图证据 | 点、线、色块和柱各使用与几何相配的图符。轨道的测量值可用色条表达，轨道的高度由数值轴标示。点阵图的匹配点和比对线段可使用各自的映射，按标记类型查读图例。 |

可[在同一图中对照链向和连带一致性](styling.md#styles)，也可[对照残基画法](residue-positions.md#compare)、[读出比对线段的颜色与宽度](dotplot-evidence.md#after)。

## 内置图例键的完整组合图谱 {#key-atlas}

以下四列图谱覆盖 ggchord 紧凑图例键七种角色的全部 127 种非空组合。放大的图例键取自使用同一个相容离散标度的实绘。点击可放大查看，键旁的字母用于辨认图符。

图谱中的每种角色采用一种代表样式。其他图例可查阅[图例类型](#guide-types)、[轨道、点阵图和残基图例](#domain-keys)及 [Fusion 的独立图例键](#fusion-guides)。例如，带[端点渐变或尖端](../../man/geom_link_ribbon.Rd)的连带仍属于 Ribbon 角色。

绘制时，ggchord 按固定模板摆放每个离散断点实际参与的图符，并用训练后的图例项和图层样式检查图例键的空间。标度另行根据数据训练。测量输出设备上的物理尺寸或自适应布局时，同一次渲染也可能再次生成这些键。

| 字母 | 角色 | 图谱所用的图层 |
| --- | --- | --- |
| B | 序列骨架 | `geom_seq()` |
| G | 基因 | `geom_gene()` |
| F | 特征 | `geom_feature()` |
| P | 引物 | `geom_primer()` |
| S | 位点 | `geom_site()` |
| L | 点到点连接 | `geom_link_line()` |
| R | 区间连带 | `geom_link_ribbon()` |

### 单角色与双角色 {#atlas-pairs}

先看七种单独轮廓和 21 种两两组合。曲线 Link 是一条 S 形单线。Ribbon 的两条曲边之间留出较宽的带身，让半透明填色也有足够面积呈现。组合时，路径可以转向或缩短。位点贴近相邻图符时保持可辨，Link 可以从注释、位点或 Ribbon 上缘伸出，像一条尾巴。

{{step:legend-key-atlas:singles-pairs}}

### 三角色 {#atlas-triples}

在 35 种三角色组合中，可以看到注释并列在骨架上方、位点靠在骨架尾端、Link 和 Ribbon 分别接入骨架下缘。没有骨架时，Gene、Feature、Site 呈三角形排布。Gene + Link + Ribbon 和 Feature + Link + Ribbon 保留注释的 Link 尾部，Ribbon 靠在下方。

{{step:legend-key-atlas:triples}}

### 四角色 {#atlas-fours}

对照 35 种四角色组合。Gene 与 Feature 使用大小相近的空间，引物或位点可以排在另一行。多个角色可接 Link 时，紧凑模板依次选择骨架、基因、特征、引物、位点、连带。注释图符保持各自的轮廓方向。

{{step:legend-key-atlas:fours}}

### 五至七角色 {#atlas-dense}

最后一张图包括 21 种五角色组合、七种六角色组合和完整的七角色键。密集的键为注释、骨架和位点、两种连接分别留出空间。点连接仍可采用自身的直线或曲线路径。图符过大或空间不足时，可以在同一个键内错位或分区摆放。实际图例保留映射或固定样式，图符的接触用于示意排布方式。

{{example:legend-key-atlas}}

[图谱 R 源码](../../website/examples/legend-key-atlas.R)

## 设置标题、顺序、图符和间距 {#layout}

| 想调整什么 | 对应设置 |
| --- | --- |
| 修改图例标题或条目名称 | 用标度的 `name` 和 `labels`；普通视觉属性的标题也可用 `labs()`。用 `breaks` 选择显示的值和顺序，保持值和标签对应。 |
| 排列一套图例中的键 | 用 `guide_legend(nrow = ...)` 或 `ncol` 设置排列方式，`reverse = TRUE` 可反转顺序。要单独调整这套图例的外观，可传入图例自己的 `theme`。 |
| 排列多套图例 | 给各图例设置 `order`，用 `theme(legend.position = ...)` 选择默认位置，用 `legend.box` 调整多套图例的排列。单套图例也可用自身的 `position` 设在另一侧。 |
| 让主图符号在键中更好辨认 | 用 `guide_legend(override.aes = list(alpha = 1))` 单独修改键内样式，用图层的 `key_glyph` 选择图符绘制函数。 |
| 让图例适合图幅 | 用物理单位设置 `legend.key.width` 和 `legend.key.height`；色条长边要给相邻刻度留出足够距离。[`render_policy(mode = "adaptive")`](../../man/render_policy.Rd) 可在允许的范围内重排图例，显式设置优先。按[目标导出尺寸](output.md)再次核对。 |

普通标度可以用 `guides(fill = ...)`，也可以直接设置标度的 `guide` 参数。对于独立作用域，在交给 `scale_for()` 的标度上设置 `guide`，让设置作用于选定图层。`show.legend = FALSE` 隐藏一个图层的图符，`guide = "none"` 隐藏一个标度的图例，`theme(legend.position = "none")` 隐藏图例框。

## 在 Fusion 中保留或收集图例 {#fusion-guides}

[`ggchord_fusion()`](../../man/ggchord_fusion.Rd) 支持 `guides = "auto"`、`"keep"` 和 `"collect"`。`"auto"` 允许上一层组合收集外置图例；`"keep"` 划定保留本地图例的边界；`"collect"` 收集符合条件的外置图例。面板内图例留在各自面板。同一侧的图例如果含义和外观都等价，可以去重。组合图的根主题可将收集到的图例放到同一条外边。

如果不同面板需要严格共用一种映射，可在 [`scale_for()`](../../man/scale_for.Rd) 中用 `panel_path` 和 `layer_id` 指定图层，共同训练一个值域。图例收集再汇集各层已经绘出的图例。[查看同时演示这两个步骤的 Fusion 示例](fusion-panels-guides.md#legends)。

[六面板旗舰图](case-fusion.md#map)里有两组与连带有关的图例。**Correspondence**（首页预览中称为 **Links**）对直接加在 Fusion 组合图上的跨面板连带使用离散填色标度。A–B、A–C 和 C–D 各画一个弯曲较缓的独立连带键，并保留图层的不透明度。**Identity (%)** 来自各面板内部的连带，填色映射百分比一致性，收集上来后显示为分级色条。

## 怎样排查图例缺失、重复或拥挤？ {#troubleshooting}

1. **检查映射和图层。** 看 `aes()` 里是否用了预期的变量，再核对 `show.legend`。如果出现了意外的固定样式图符，检查对应图层是否用 `TRUE` 强制参与。
2. **检查标度和图例。** 对照各层的变量、断点和显示标签，确认 `scale_for()` 选中了哪些层，以及标度或 `guides()` 是否隐藏了图例。
3. **调整空间。** 可以用 `theme(legend.position = "bottom")` 把图例移到底部，或用 `grid::unit()` 设置 `legend.key.width` 和 `legend.key.height`，给图符更多空间。最后按[目标导出尺寸](output.md)检查图例键。

如果 Fusion 中出现重复图例，再查各面板的断点、图符样式、图例位置和收集规则。同一个值在不同面板用了两种颜色时，检查图层的标度作用域。
