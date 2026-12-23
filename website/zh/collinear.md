当你需要沿多条基因组比较基因顺序、倒位和相对距离时，使用 `coord_collinear()` 将序列排成平行行。每条序列都保留各自的真实坐标标尺，因此跨行交叉的连接带会立刻揭示重排关系，同时完整保留每一个来源区间。

## 在两行上定位一对匹配区间 {#draw}

`coord_collinear()` 默认将每条参考序列排在水平行上（`axis = "x"`）。这里 A 长 100 bp、B 长 80 bp，顺着连接带即可从 A 的 20–40 bp 读到 B 的 30–50 bp。

{{example:views-collinear}}

## 加入一条更窄的匹配区间 {#adapt}

第二行记录连接 A 的 70–75 bp 与 B 的 10–15 bp。它在每条参考上仅跨 6 个碱基，因此肉眼可见比第一条带窄得多。

{{example:first-collinear}}

沿 A 从低坐标读到高坐标，宽匹配在前、窄匹配在后；沿 B 从低坐标读到高坐标，则是窄匹配在前。两带相交立刻提示这两个位点在当前排列下发生了位置重排。要判断单条比对自身的链向，则需核对 `strand` 与 `strand2` 字段。

## 调节行距、对齐、弯曲度与共享坐标轴 {#shared-axis}

`coord_collinear()` 为常见的比较布局提供了专门的物理控制参数：

- `axis = "y"` 可将水平行切换为竖直列；
- `row_gap`（单位 mm）控制平行行间距，`segment_gap` 控制同一行内多个窗口的间距；
- `align`（`"left"`、`"center"`、`"right"`，或配合 `anchor` 表使用 `"anchor"`）可按同源地标对齐各行；
- `curvature` 可使共线性骨架平滑弯曲，构建拱形共线性视图；
- 结合 `layout_sequences(group_by = seq_groups(...))` 与 `geom_seq_group_label()` 可对进化支或染色体进行分组标注。

当多条直线行共用同一坐标起点、方向和比例尺时，可以改用共享位置坐标轴，而不必在每行重复刻度：

```{.r}
scale_seq_continuous(
  guide = guide_seq_axis(placement = "shared")
)
```

需要把轴放在顶部时设置 `position = "top"`（`axis = "y"` 时可用 `"left"` 或 `"right"`）。只要各行的起点、方向或长度比例不一致，就应保留默认的局部坐标轴。

## 阅读非相邻行之间的连接 {#neighbours}

在[四基因组共线性案例](case-collinear.md)中，一个连带图层负责连接相邻行，另一个图层则将长程匹配绕过中间行路由。若某一行被翻转或平移，请始终对照它的序列标签与刻度尺核验两端位置。

> **数据与操作延伸阅读：** 等长模式、翻转行和 `seq_groups()` 见[序列布局、窗口与分组](multi-sequence-layout.md)，基因分道见[特征排布与标签绑定](annotations.md)，在共线性行上下添加信号轨带见[定量轨道](tracks.md)。

继续阅读[双链配对与末端极性](collinear-pairs.md)。

## 旗舰图 {#flagships}

查看整合了基因箭头、跨行连带与地标标注的四基因组共线性旗舰图。

{{flagships:collinear}}
