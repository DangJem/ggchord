在基础放射星图之上，`coord_spokes()` 提供了中心孔径、辐条弧度、分支扇区间隔，以及沿各辐条外挂定量轨带的精细控制。

## 中心留白、辐条弯曲与分组扇区 {#geometry}

四个核心参数决定辐条图的整体几何：

- **`inner_radius`** 在中心留出开阔空间（常用 `0.20`–`0.35`），避免各序列起点挤作一团。
- **`start_angle`** 整体旋转星图，将核心序列摆到最易读的方位角。
- **`curvature`** 让直线辐条呈现柔和弧线。
- **`group_gap`** 配合 `layout_sequences(group_by = seq_groups(...))` 将不同分支拉开成清晰扇区。

需要跨越中间辐条连接时，搭配 `geom_link_ribbon(avoid = "smooth")` 即可平滑绕行。

## 沿放射辐条挂载定量轨带 {#tracks}

`coord_spokes()` 与 `coord_collinear()` 共享同一套 `(along, across)` 局部轨带坐标，任何由 `layout_track()` 声明的轨带都能直接贴附在每条辐条旁。下例在四条分组辐条外侧挂入 GC% 面积轨带（`geom_track_area()`），并用 `scale_for(..., tracks = "gc")` 独立限定纵轴刻度。

{{example:spokes-geometry-tracks}}

> **数据与操作延伸阅读**：[定量轨带](tracks.md)、[序列布局、窗口与分组](multi-sequence-layout.md)、[标度作用域](scale-scope.md)。
