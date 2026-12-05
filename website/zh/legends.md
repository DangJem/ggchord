图例说明颜色等视觉属性如何表达数据。可以从 `aes()` 中映射的值出发，依次查看标度怎样分配颜色、图例怎样显示这些值，以及每个键里的图符由哪些图层绘制。

## 图层为什么会出现在图例里？ {#participation}

示例有两条参考序列 A（100 bp）和 B（80 bp），每条各有一条基因。骨架将 `colour` 映射到 `accver`。基因层使用固定的深色填充，图例选项采用默认的 `show.legend = NA`，所以 A、B 两个图例键只显示骨架。

{{step:legend-layer-participation:fixed}}

在固定样式的基因层设置 `show.legend = TRUE`，便可让它参与已有的参考序列图例。本例的两个骨架键各多出一支深色箭头，箭头的固定填色没有为标度训练提供数据。设置 `show.legend = FALSE` 可隐藏该层的图例图符，也可以用 `c(fill = FALSE)` 等具名设置控制某个视觉属性的参与。

{{step:legend-layer-participation:forced}}

## 图层什么时候共用一个键？ {#combined-keys}

现在把基因的 `fill` 也映射到 `accver`。这里的 `colour` 和 `fill` 使用兼容的离散标度，训练所得的类别和顺序一致。ggchord 在每个参考序列的键里一起绘制骨架和箭头。每个键对应一个类别，键中图符的排布帮助读者认出主图里的图形。

{{step:legend-layer-participation:shared}}

判断图层能否组合时，要一起看映射、断点和图例设置。不同数据列的显示标签即使恰好相同，仍可能需要分开绘制图符或使用不同图例。要表达另一个变量，可以为它选用合适的标度和标题。本例保留骨架颜色对参考序列的区分，再用指向基因层的 [`scale_for()`](../../man/scale_for.Rd) 让箭头填色区分链向。

{{example:legend-layer-participation}}

## 什么时候用分类键、连续色条或分级色条？ {#guide-types}

| 希望读者读出的值 | 图例 | 从图符读到的信息 |
| --- | --- | --- |
| 离散类别，如参考序列或链向 | `guide_legend()` | 每个键标出一个类别，并展示对应的图符。 |
| 数值测量，如使用连续映射的信号 | `guide_colourbar()` | 对照渐变及数值刻度读取颜色。 |
| 划分成数值区间的百分比一致性 | [`scale_fill_pident()`](../../man/scale_fill_pident.Rd) 及其默认的分级色条 | 填色对应一个数值区间。每级色块的长度与区间宽度成比例。 |

[在同一张图上读链向键和分级一致性色条](styling.md#styles)。一致性默认以 0、50、80、90、95 和 100% 为界，接近 100% 的区间在色条上更窄。

## 怎样排查图例缺失、重复或拥挤？ {#troubleshooting}

1. **检查映射和图层。** 看 `aes()` 里是否用了预期的变量，再核对 `show.legend`。如果出现了意外的固定样式图符，检查对应图层是否用 `TRUE` 强制参与。
2. **检查标度和图例。** 对照各层的变量、断点和显示标签，确认 `scale_for()` 选中了哪些层，以及标度或 `guides()` 是否隐藏了图例。
3. **调整空间。** 可以用 `theme(legend.position = "bottom")` 把图例移到底部，或用 `grid::unit()` 设置 `legend.key.width` 和 `legend.key.height`，给图符更多空间。最后按[目标导出尺寸](output.md)检查图例键。

有多个面板时，参见 [Fusion 的面板标度与图例收集](fusion-panels-guides.md#legends)。
