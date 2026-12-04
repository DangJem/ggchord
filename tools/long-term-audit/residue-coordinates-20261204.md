# 字符坐标、物理格形与来源反查

在 v0.50.0 开发树及 ggplot2 4.0.3 中，`ggchord(seqs)` 读取完整参考序列表后默认建立弦图。`ggchord(cells)` 读取完整比对字符表时调用 `ggplot2::coord_fixed()`，默认比例为 1。本机安装的 ggplot2 将这一坐标实现为 `CoordCartesian`。

## 方格的条件

在 780 × 430 px、120 dpi 的 PNG 中给每个单元一种可识别的填色，逐像素读取完整、不含描边的色块。默认坐标下，四列两行的格子约为 169 × 169 px，一列两行也是 169 × 169 px。只保留一行时为 172 × 172 px。给离散 y 设置 `expansion(add = 2)` 后为 92 × 92 px，设置 `add = 0` 后为 172 × 172 px。调节扩展改变留白和绝对大小，默认仍维持 1:1 的物理比例。栅格化可能引入 1 px 差异。

`coord_fixed(ratio = 2)` 的格子约为 84 × 169 px。主动使用 `theme(aspect.ratio = .16)` 会得到约 172 × 52 px 的格子，强制给面板分配 120 × 20 mm 也会改变格形。同一比例下把视口裁到 x = 0.8–4.2 时，完整的内部格为 186 × 186 px，边缘可见部分为 130 × 186 px。准确的说法是“默认情况下，完整显示的每个字符格都是正方形”。

## 公开入口的 51 个组合

每个单元格分别记录“实际绘制 / 显式登记”两个结果。登记使用同一数据和 `register_ggchord_alignment()`。A、B 两行包含已知正反链、真实字母和空位。

| 坐标或条件 | geom_residue | geom_residue_text | geom_residue_tile |
| --- | --- | --- | --- |
| 默认 coord_fixed(1) | 通过 / 通过 | 通过 / 通过 | 通过 / 通过 |
| coord_fixed(2) | 通过 / 通过 | 通过 / 通过 | 通过 / 通过 |
| coord_cartesian() | 通过 / 通过 | 通过 / 通过 | 通过 / 通过 |
| scale_x_reverse() | 通过 / 通过 | 通过 / 通过 | 通过 / 通过 |
| coord_cartesian(reverse = "x") | 通过 / 通过 | 通过 / 通过 | 通过 / 通过 |
| coord_flip() | 通过 / 拒绝 | 通过 / 拒绝 | 通过 / 拒绝 |
| coord_polar() | 拒绝 / 拒绝 | 拒绝 / 拒绝 | 拒绝 / 拒绝 |
| coord_transform(x = "identity") | 拒绝 / 拒绝 | 拒绝 / 拒绝 | 拒绝 / 拒绝 |
| scale_x_log10() | 拒绝 / 拒绝 | 拒绝 / 拒绝 | 拒绝 / 拒绝 |
| coord_cartesian(xlim = c(2, 3), expand = FALSE) | 通过 / 拒绝 | 通过 / 拒绝 | 通过 / 拒绝 |
| facet_wrap(vars(strand))，固定标度 | 通过 / 拒绝 | 通过 / 拒绝 | 通过 / 拒绝 |
| coord_chord() | 拒绝 / 拒绝 | 拒绝 / 拒绝 | 拒绝 / 拒绝 |
| coord_collinear() | 拒绝 / 拒绝 | 拒绝 / 拒绝 | 拒绝 / 拒绝 |
| coord_radial_synteny() | 拒绝 / 拒绝 | 拒绝 / 拒绝 | 拒绝 / 拒绝 |
| coord_sankey() | 拒绝 / 拒绝 | 拒绝 / 拒绝 | 拒绝 / 拒绝 |
| coord_circular() | 拒绝 / 拒绝 | 拒绝 / 拒绝 | 拒绝 / 拒绝 |
| coord_dotplot() | 拒绝 / 拒绝 | 拒绝 / 拒绝 | 拒绝 / 拒绝 |

三种字符层使用相同的格子定位规则。六种序列 Coord 均在构建过程中报出需要独立的 Cartesian 字符面板。显式对数位置标度也会报错。已登记的字符面板按上述五种有效配置做 Auto Fusion 放大均成功，区间所含的间隙保留。翻轴、分面或裁掉已登记格子中心的视口不能用于 Fusion 来源登记。若仅裁去第一格的边缘而保留全部格心，登记本身可以成功；连接区间恰好覆盖那一格时，Fusion 还会检查区间外边缘并拒绝越界。

## 序列总览怎样配字符详图

另从公开入口建立一行带空位的 A = AC-G，前三个真实来源地址为 10、11、12。用同一张字符详图分别配六种序列总览，实际打印整幅 Fusion，并检查区间 10–12 的引导线能否建立。

| 序列总览 | 在该坐标上直接加三种字符层 | 与字符详图并排 | 从该总览的一个来源区间连到字符详图 |
| --- | --- | --- | --- |
| 弦图、单序列圆图、共线性图、径向共线图 | 均不支持 | 支持 | 支持 |
| 桑基图 | 不支持 | 支持 | 支持。同一参考出现两次时，指定相应的显示实例，本例为 `left:A` |
| 比对点图 | 不支持 | 支持 | 不支持。点图中的一个位置由查询轴和目标轴共同确定，单个区间不足以选定起点 |

比较空位对应的第三列与其右侧的 G 可以看出区别。第三列没有可以标在参考序列上的碱基，第 4 列却要保留在正确的比对位置。要在圆图上一处已知地址写一个 G，实绘检查了 `geom_site()` 加 `geom_site_label()`。要同时保留空位和每一列的对应关系，则让 `geom_residue()` 在独立面板画比对。现有固定比例坐标已完整表达这个格子布局。沿弧或沿轨道排整段真实字母需要另外定义链向、空位和显示实例，属于一项独立设计。仅新增一个固定比例坐标的别名无法提供这些规则。

## 翻轴、分面的实际排布

独立实绘使用 A = AC-G、B = TGCA。翻轴后 A 的四个格子位于左列（x = 225 px），B 位于右列（x = 566 px），原来的比对列 1–4 均自下往上排列。按 `accver` 固定标度分面时，左面板只含 A，右面板只含 B，每行四格按原顺序由左到右排列。逐格检查了填色和字形，也检查了纯文字与纯色块两个入口。按相同字号截取单个字形，与未翻轴时的同一字符对齐后，二值字形掩码全部一致，包括第三列的空位符号。固定比例配合 `facet_wrap(scales = "free_y")` 会被 ggplot2 拒绝。

## 最小复现与往返

```r
library(ggchord)
library(ggplot2)

cells <- as_ggchord_alignment(
  c(A = "AC-G"), "DNA",
  source_data = data.frame(accver = "A", start = 100, strand = "+")
)
p <- ggchord(cells) + geom_residue()
p
p + coord_cartesian()
p + coord_fixed(ratio = 2)

m <- measure_ggchord_layout(p, width = 5, height = 3, device = "pdf")
hits <- map_ggchord_position(m, data.frame(accver = "A", pos = 3:4),
                             from = "local", to = "source")
hits[c("pos", "source_position", "status", "reason")]
```

第 3 列是空位，结果为 `NA, unavailable, gap`。第 4 列是 G，结果为 `102, available`。从来源 102 反向查得第 4 列。换成纯文字或纯色块，输出相同。从第 1、3、4 列查出面板坐标，再用返回的 x/y 向来源反查，在默认坐标、反向 x 标度、反向 Cartesian x 轴三种配置中均分别得到 100、空位、102。阴性对照中，`ggchord() + geom_residue(data = cells)` 仍要求完整参考表，用字符表起图应写 `ggchord(cells)`。
