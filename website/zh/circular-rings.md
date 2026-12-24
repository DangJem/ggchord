除单分子质粒图之外，`coord_circular()` 还原生支持**同心多环布局**。将序列分组放置到不同同心圆环上，即可在同一圆盘内并排比较相关基因组、质粒或亚基因组，同时为各环保留独立定量轨带，并在环间走廊 清晰地路由跨环同源连带。

## 将序列分配到同心多环 {#allocate}

设置 `rings = "groups"`（配合 `layout_sequences(group_by = seq_groups(...))`）可让每个序列组独占一圈，设置 `rings = "sequences"` 则让每条序列各占一圈。用 `layout_ring()` 为各环分别指定相对半径 `radius`、环间物理间距 `gap`（单位 mm），或角度对齐方式 `align` / `anchor`。

{{example:circular-multi-ring}}

在这个示例中：

1. `seq_groups(by = "ring_group", order = c("Outer", "Inner"))` 将 `A1`、`A2` 放到外环（`radius = 1.0`），将 `B1`、`B2` 放到内环（`radius = 0.56`）。
2. `scale_for(scale_y_continuous("Signal"), tracks = "signal", by = "ring")` 为每个环独立训练 Y 轴数值域，避免低幅值的外环信号（`2–7`）被高幅值的内环信号（`10–28`）压扁。
3. `geom_link_ribbon(..., route = "radial", crossing = "allow")` 直接在外环与内环之间沿径向绘制跨环连接带。

## 物理净空检查与跨环路由 {#routing}

多环布局严格按毫米核查物理净空：如果两个圆环加上各自的特征层、轨带厚度与环间距在目标画布尺寸下放不下，`ggchord` 会直接报告确切的毫米缺口，而不会静默叠压。

当连接跨越三层或更多同心环时，`route = "radial"` 会按带体的完整轮廓（包含带宽度）检测是否穿越中间圆环：

- `crossing = "auto"`（默认）保留该科学关系，并在穿越中间环时发出汇总警告；
- `crossing = "error"` 一旦检测到穿越中间环立即报错停止；
- `crossing = "allow"` 允许穿越并静默绘制。

## 三环级联与圆心标题 {#three-rings}

仅连接严格相邻的环层——例如将内环 `pUC19` 连向中环 `pBR322`，再将 `pBR322` 连向外环 `pETDuet-1`——可令每条同源连带安分落于各自环廊之内，彻底避免跨越中间圆环。加入 `geom_seq_label_circle_center()` 即可在最内环中央安放利落的总标题，让环形构图更加均衡。

{{example:circular-three-rings}}

> **数据与操作延伸阅读：** `seq_groups()` 的完整用法见[序列布局、窗口与分组](multi-sequence-layout.md)，按环隔离轨带标度见[定量轨道](tracks.md)与[标度作用域](scale-scope.md)。

六质粒真实数据的完整三环构图见[三环质粒谱系比较图](case-circular-rings.md)，或继续阅读[密集质粒图的阅读与调优](circular-density.md)。
