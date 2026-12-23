`coord_grid()` 面板并不止于彩色字母。由于每个单元格同时带有比对列号 `column` 与来源位置 `pos`，你可以在同一坐标系中直接叠加列级定量轨带、区间特征、碱基间酶切切点、链内配对弧线以及跨行连接带。

## 列轨带、边界切点与配对弧线 {#overlays}

下方示例先用 `alignment_statistics()` 计算每一列的非空位占空率，并在上方以柱轨（`geom_track_col()`）呈现；在参考行上用 `geom_cuts(..., coord_space = "column")` 标出真实的碱基间边界，并用 `geom_link_line(..., route = "arc", coord_space = "column")` 连接同一行内的一对配对碱基。

{{example:grid-cuts-arcs}}

## 列空间与来源空间 {#spaces}

向网格面板添加 `geom_feature()`、`geom_site()`、`geom_cuts()`、`geom_link_line()` 或 `geom_link_ribbon()` 时，设置 `coord_space = "column"` 可直接按比对列号定位，设置 `coord_space = "source"` 则自动跨越内部空位将来源序列位置投影到比对列上。

- `geom_link_line(route = "arc")` 连接同一折行块内**同一行**上的两个位置（适合 RNA 茎环或回文结构）。
- `geom_link_line(route = "straight" / "curve")` 与 `geom_link_ribbon()` 连接同一折行块内的**不同行**，并在跨越内部空位时保留完整的外侧单元格边界。
- 跨越不同折行块的连接会显式报错，绝不绘制具误导性的跨块连线。

> **数据与操作延伸阅读：** 全部轨带几何与网格四侧轨带见[定量轨道](tracks.md)，为轨带绑定 Y 轴标度见[标度作用域](scale-scope.md)。

继续阅读[仙人掌叶绿体 DNA 比对网格旗舰案例](case-grid.md)。
