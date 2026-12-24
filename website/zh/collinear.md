当核心生物学问题是**基因排列顺序、倒位或相对物理距离**时，平行直尺比弯曲圆弧更容易直读。`coord_collinear()` 将各序列排布在平行横行（或竖列）上，同时完整保留每条序列自身的真实刻度。

## 在两行直尺间追踪一对区间 {#draw}

默认情况下（`axis = "x"`），`coord_collinear()` 自上而下水平排布序列。这里 A 长 100 bp、B 长 80 bp，连带将 A 的 20–40 bp 直接连至 B 的 30–50 bp。

{{example:views-collinear}}

## 用第二条连带识别重排 {#adapt}

新增一条 6 bp 短匹配（A 70–75 bp ↔ B 10–15 bp）。两端宽度忠实反映 6 bp 跨度，两条连带的交叉立刻揭示这两个位点在 A 与 B 上呈相反次序。

{{example:first-collinear}}

连带交叉说明在当前排布下两处区间的**相对次序发生倒置**；要判断单条比对本身是否处于反向链，请核对 `strand` 与 `strand2`（或用 `layout_sequences(orientation = ...)` 翻转某行查看）。

## 调节行距、对齐方式、弯曲度与共享坐标轴 {#shared-axis}

`coord_collinear()` 的五项布局控制覆盖绝大多数共线性场景：

- `axis = "y"` 切换为竖向列排布，适配窄高型期刊栏宽。
- `row_gap`（mm）控制行间距离，`segment_gap` 控制同行多窗口间隔。
- `align`（`"start"`、`"center"`、`"end"` 或配合 `anchor` 表的 `"anchor"`）按端点、中点或同源地标对齐长度不等的序列。
- `curvature` 可为共线性骨架加入柔和弧度。
- `layout_sequences(group_by = seq_groups(...))` 配合 `geom_seq_group_label()` 为分支加括号分组。

当所有行起点、比例尺与方向一致时，可用单条全局坐标轴替代重复的逐行刻度：

```{.r}
scale_seq_continuous(
  guide = guide_seq_axis(placement = "shared")
)
```

若各行起点、方向或等长缩放（`length_mode = "equal"`）不一致，则应保留默认的逐行独立坐标轴。

## 阅读非相邻行之间的连带 {#neighbours}

在[四基因组共线性图旗舰案例](case-collinear.md)中，一层连带连接相邻行，另一层连带则跨过中间行连接远距匹配。序列经翻转或平移后，务必结合名称标签与刻度尺核对端点。

> **数据与操作延伸阅读**：[序列布局、窗口与分组](multi-sequence-layout.md)、[特征排布与标签绑定](annotations.md)、[定量轨带](tracks.md)。

继续阅读：[双链配对与酶切视图](collinear-pairs.md)。

## 旗舰图 {#flagships}

查看完整的四基因组共线性旗舰图，了解基因箭头、相邻与跨行连带以及精选地标标注的组合效果。

{{flagships:collinear}}
