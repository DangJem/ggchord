由于 `coord_grid()` 中每个单元格同时携带比对列号 `column` 与来源位置 `pos`，你可以在同一坐标系内直接叠加按列统计的定量轨带、碱基间酶切切口与行内配对弧线。

## 列轨带、酶切边界与配对弧线 {#overlays}

下例先用 `alignment_statistics()` 计算每列非缺口占据率并绘入顶部柱状轨带（`geom_track_col()`）；在参考行上，用 `geom_cuts(..., coord_space = "column")` 标出碱基间交错酶切，再用 `geom_link_line(..., route = "arc", coord_space = "column")` 绘制同一行内的配对弧线。

{{example:grid-cuts-arcs}}

## 比对列空间与来源坐标空间 {#spaces}

网格上的叠加图层支持两种显式坐标空间：

- `coord_space = "column"` 直接按离散比对列号定位；
- `coord_space = "source"` 自动将 1 基来源位置跨过内部缺口投影到对应列。

行内弧线（`route = "arc"`）连接同一折行块内单行上的两个位点；跨行直线或曲线连接同一块内的不同行。若连接横跨不同折行块，系统会直接报错，避免绘制断裂失真的跨块连线。

> **数据与操作延伸阅读**：[定量轨带](tracks.md)、[标度作用域](scale-scope.md)。

继续阅读：[蛋白质比对、参考点差与序列标识模式](grid-proteins.md)，或浏览[查尔酮合酶蛋白比对旗舰图](case-grid.md)。
