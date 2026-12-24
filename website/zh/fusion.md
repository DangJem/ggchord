在单一坐标系里同时看清整条基因组与 60 bp 的碱基基序在物理上是不可能的——在全基因组尺度下，单个碱基连一个像素都占不到。`ggchord_fusion()` 将多个独立的 `ggchord` 面板排在同一画布上，并用真实的生物学区间跨面板桥接对应关系。

## 并排放置两个独立视图 {#draw}

先准备两张独立的图：圆图 `coord_circular()` 中的 A（100 bp）与竖向共线性图 `coord_collinear()` 中的 B（80 bp）。将它们按命名列表传给 `ggchord_fusion()`，再用 `layout_fusion_grid()` 并排排布。

{{example:fusion-panels}}

两个面板各自保留自己的坐标系与刻度尺（`1..100` 对 `1..80`）；此时它们只是共享版面网格，尚未建立跨面板关联。

## 用跨面板连带桥接对应区间 {#adapt}

直接在 `ggchord_fusion()` 根对象上叠加 `geom_link_ribbon()`，同时映射 `panel_path` / `panel_path2` 与标准 `seq_id/start/end`。连带随即把 `overview` 中 A 的 20–40 bp 精确连接到 `detail` 中 B 的 30–50 bp。

{{example:first-fusion}}

此例中 `overview` 与 `detail` 展示的是两条不同序列（A 与 B），因此桥接代表跨序列匹配；若两个面板展示的是**同一条序列**的全长与局部窗口，同样的跨面板连带就会自然充当精确的局部放大引线。

## 后续阅读 {#shared-guides}

按需进阶学习[面板排列、标度与图例](fusion-panels-guides.md)、[连接跨面板源区间](fusion-source-links.md)、[自动放大与手工对应](fusion-magnification.md)、[放大到真实字符](fusion-characters.md)以及[自由面板矩形定位与跨尺度桥接](fusion-custom-layout.md)。

> **数据与操作延伸阅读**：[标度作用域](scale-scope.md)、[图例与图例键](legends.md)、[测量与导出](output.md)。

## 旗舰图 {#flagships}

在六面板旗舰组合图中，沿一个同源区段从四基因组全局一路追踪至局部基因簇与 60 个真实碱基。

{{flagships:fusion}}
