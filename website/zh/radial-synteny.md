`coord_spokes()` 将每条参考序列投影为从中心向外辐射的直线标尺。它保留了直尺刻度的直观读数，同时在辐条之间留出宽阔的扇形走廊，非常适合展示一条核心基因组与多条伙伴序列的对应关系。

## 沿两条辐条追踪连带 {#draw}

从序列 A（100 bp）与序列 B（80 bp）的一对匹配（A `20–40` → B `30–50`）起步。顺着中心向外指的骨架箭头，直接对照各自刻度读取端点。

{{example:views-radial}}

## 将一条查询辐条连向多条伙伴 {#adapt}

加入序列 C（60 bp）和第二条匹配（A `70–75` → C `10–15`），两条连带便自然展开在各自扇区中。调节 `start_angle` 旋转中心、`inner_radius` 调整中心孔径、`curvature` 轻度弯曲辐条，或用 `group_gap` 搭配 `seq_groups()` 分开不同分支。

{{example:first-radial}}

## 让跨辐条连带平滑绕行 {#routing}

当匹配需要跨越中间辐条时，设置 `geom_link_ribbon(..., avoid = "smooth")` 可引导连带优雅绕过中间骨架而保持两端位置精确。对照[四基因组辐条图旗舰](case-radial.md)与[弦图旗舰](case-chord.md)，可以看到视觉路径长度的变化绝不会扭曲真实区间跨度。

> **数据与操作延伸阅读**：[序列布局、窗口与分组](multi-sequence-layout.md)、[灵活参数](parameters.md)。

继续阅读：[辐条几何控制、分组扇区与外挂轨带](spokes-layout.md)。

## 旗舰图 {#flagships}

查看完整的四基因组辐条图旗舰案例，浏览放射骨架、CDS 箭头、平滑跨辐条连带与外围名称标注。

{{flagships:radial-synteny}}
