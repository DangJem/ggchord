在入门课中你已经看到 `coord_spokes()` 如何把每条参考序列投影为从中心枢纽向外放射的直尺。若要将辐条图打磨成可发表的多基因组主图，还需掌握中心留空、辐条微弯、支系扇区分组以及沿辐条挂载定量轨带的方法。

## 中心留空、辐条弯曲与扇区分组 {#geometry}

`coord_spokes()` 中的四个核心参数主导整体星状几何形态：

- **`inner_radius`** 在圆心留出洁净枢纽空腔（如 `0.25`–`0.35`），避免所有序列起点挤成一点。
- **`start_angle`** 旋转整幅星图，让核心参考对齐最自然的阅读方位。
- **`curvature`** 将笔直辐条轻柔弯曲为流畅弧线，缓和相邻辐条间的连接过渡。
- **`group_gap`** 与 `layout_sequences(group_by = seq_groups(...))` 协同工作，将不同进化支分隔为清晰的扇区组。

当同源连带跨过中心枢纽连接非邻接辐条时，在 `geom_link_ribbon()` 上组合使用 `curvature` 与 `avoid = "smooth"`，即可让连带平顺绕行而非在圆心缠结。

## 为放射辐条挂载定量轨带 {#tracks}

由于 `coord_spokes()` 投影的是与 `coord_collinear()` 完全一致的局部 `(along, across)` 语法，任何通过 `layout_track(..., side = "positive")` 或 `side = "negative"` 定义的定量轨带都能无缝贴附到每条辐条两侧。下例将四条噬菌体基因组分为两个支系（`group_gap = 26`），沿每条辐条铺设 1,500 bp 滑窗 GC% 面积轨带（`geom_track_area()`），并将序列名锚定在辐条末端之外。

{{example:spokes-geometry-tracks}}

> **数据与操作延伸阅读：** 掌握全部十类定量轨带几何见[定量数据轨](tracks.md)，序列分组规则见[序列布局、窗口与分组](multi-sequence-layout.md)，轨带独立 Y 轴标度见[轨带与视觉标度作用域](scale-scope.md)。
