质粒、细菌染色体和细胞器基因组没有物理末端：碱基 `L` 直接首尾相连回到碱基 `1`。`coord_circular()` 将单条参考闭合成连续 360° 圆环（或将多条参考排布为同心多环），同时完整保留精确的 `1..L` 坐标并平滑处理跨原点特征。

## 绘制并定向环形骨架 {#draw}

在参考表中登记分子名称和全长（通过 `as_ggchord_seq(..., topology = "circular")` 添加 `topology = "circular"` 可为读取器与校验器显式标记环状拓扑，而 `coord_circular()` 也能直接闭合普通两列表格）。默认情况下，`coord_circular()` 将碱基 `1` 置于 12 点钟方向并按顺时针递增刻度。

{{example:puc-backbone}}

## 在不改坐标的前提下堆叠重叠特征 {#adapt}

在 R 上叠加两个重叠基因：12–40 bp 的正链箭头与 32–55 bp 的负链箭头。`position_lanes()` 会将它们沿径向排布在环内不同轨道上，使 32–40 碱基在两个特征上依然沿半径严格对齐。

{{example:first-circular}}

由于分道只沿径向调整毫米偏移，两支箭头的起止点仍精确对应记录中的碱基位置。

## 单环质粒图常用控制项 {#single-ring-controls}

四个简洁控制项即可把基础圆环打造成清爽的质粒图谱：

| 控制项 | 用途 |
| --- | --- |
| `coord_circular(start_angle = 90, radius = 0.85, fit = "labels")` | 旋转碱基 `1` 方位、适当收小半径给外侧引线留白，并自动扩展标签边距 |
| `geom_seq(shape = "double", thickness = 1.4)` | 绘制经典双线质粒双链轨道而非单线 |
| `geom_seq_label_circle_center(aes(label = ...))` | 将质粒名称与全长居中放置在圆环中央 |
| `theme_ggchord_plasmid()` | 专为环形质粒图调优的简洁画布主题 |

下一节：在[圆图特征与跨原点区间](circular-intervals.md)中处理跨越碱基 1 的分段特征并定制特征形状。

> **数据与操作延伸阅读：** [用 `shape_spec()` 定制特征形状](feature-shapes.md)、[特征排布与标签绑定](annotations.md)以及[定量轨带](tracks.md)。

## 旗舰图 {#flagships}

探索 `coord_circular()` 的两种核心模式：高密度单环[pETDuet-1 质粒图](plasmid-duet.md)、入门[pUC19 图谱](case-circular.md)，以及同心[三环质粒谱系比较旗舰图](case-circular-rings.md)。

{{flagships:circular}}
