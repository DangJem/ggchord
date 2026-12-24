在基础星形布局之上，`coord_spokes()` 进一步提供枢纽孔径、柔和曲率、支系扇区间距、外置末端标签，以及沿每根放射轴直接挂载定量轨带的完整控制能力。

## 枢纽孔径、辐条曲率与分组扇区 {#geometry}

四个参数共同塑造辐条框架：

- **`inner_radius`** 打开中心圆孔空间（通常取 `0.20`–`0.35`），避免各序列起点挤在一起。
- **`start_angle`** 旋转整体星形，将核心序列置于选定的方位角。
- **`curvature`** 让直线辐条沿圆弧柔和弯曲。
- **`group_gap`** 与 `layout_sequences(group_by = seq_groups(...))` 配合，将不同支系隔开成清晰的扇区。

当连带需要避让中间辐条时，搭配 `geom_link_ribbon(avoid = "smooth")` 即可平滑绕行。若要在辐条末端之外标出序列名，可使用 `geom_seq_label(anchor = "end", label_layout = label_fixed(offset_along = 6))` 并配合 `coord_spokes(fit = "labels")` 防止裁切。

## 沿放射辐条挂载定量轨带 {#tracks}

因为 `coord_spokes()` 采用与 `coord_collinear()` 相同的 `(along, across)` 沿轴/法向轨带框架，任何通过 `layout_track()` 声明的轨带都能直接贴合在每根辐条一侧。下例在四条分组序列外侧挂载了 GC% 面积轨带（`geom_track_area()`），并用 `scale_for(..., tracks = "gc")` 独立限定其数值轴。

{{example:spokes-geometry-tracks}}

> **数据与操作延伸阅读：** [定量轨带](tracks.md)、[序列排布、窗口与分组](multi-sequence-layout.md)以及[局部标度作用域](scale-scope.md)。

继续阅读完整四基因组实战案例：[四基因组辐条图旗舰案例](case-radial.md)。
