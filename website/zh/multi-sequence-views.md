下面四幅图使用完全相同的数据——序列 A（100 bp）、序列 B（80 bp）及一条 21 bp 匹配（`A 20–40` ↔ `B 30–50`）——仅替换最后一行 `coord_*()`。对比不同投影带来的视觉焦点差异，有助于为实际课题挑出最清晰的视图。

## 按问题选择视图 {#comparison}

圆弧（`Chord`）适合总览全局，平行行（`Collinear`）适合比对顺序与距离，放射轴（`Spokes`）适合一中心对多伙伴，镜像双列（`Sankey`）适合强调查询与目标的流向角色。

{{example:guide-four-views}}

## 用圆弧总览全局关系 {#chord}

沿圆周从 B（`30–50 bp`）回溯到 A（`20–40 bp`）；A 占更长的圆弧，直接体现 100 bp 与 80 bp 的长度差。详见[弦图](chord.md)。

{{example:views-chord}}

## 用平行行读出顺序与距离 {#collinear}

两把直尺都从左端起步，同样 21 bp 的区间在较短的 80 bp 序列 B 上占比更大。详见[共线性图](collinear.md#adapt)。

{{example:views-collinear}}

## 用辐条围绕中心追踪关系 {#radial}

两条直尺从中心开口向外辐射，为连接色带留出宽阔扇区。详见[辐条图](radial-synteny.md#adapt)。

{{example:views-radial}}

## 用镜像双列区分两端角色 {#sankey}

A 位于左侧查询列、B 位于右侧目标列；未参与匹配的镜像副本依然保留以备反向连接，但绝不会虚构关系。详见[桑基双列图](sankey.md#adapt)或[序列点阵图](dotplot.md)。

{{example:views-sankey}}
