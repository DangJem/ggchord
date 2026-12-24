比较同源质粒、细胞器基因组或亚基因组时，把它们排布在**同心圆环**上，可以让保守功能盒沿径向笔直对齐在清爽的环廊之中。`coord_circular(rings = "groups")` 搭配 `layout_sequences(group_by = seq_groups(...))` 与 `layout_ring()`，可独立设定每层圆环的半径、环距与起始角度。

## 将序列分配到同心圆环 {#allocate}

传入 `rings = "groups"` 可把 `seq_groups()` 的每个分组放到一层独立同心环上（传入 `rings = "sequences"` 则每条序列独占一环）。每个 `layout_ring()` 定义对应圆环的相对半径（`radius`）与留白，而 `scale_for(..., tracks = "signal", by = "ring")` 能让外环与内环的定量轨带各自拥有独立的纵轴范围。

{{example:circular-multi-ring}}

可以看到，由于 `by = "ring"` 按环分别训练纵轴，内环幅度较大的信号（`10–28`）完全不会压扁外环幅度较小的信号（`2–7`）。

## 物理间距核查与跨环路由 {#routing}

多环布局在毫米空间严格检查物理余量：若目标画布尺寸放不下全部圆环、轨带与间隙，`ggchord` 会直接报告缺少的精确毫米数，而不会默默将圆环压叠在一起。

当 `route = "radial"` 的连带横跨三层及以上圆环时，`ggchord` 会检测连带是否穿越中间圆环：

- `crossing = "auto"`（默认）：保留关系并输出简洁的跨环汇总警告；
- `crossing = "error"`：一旦检测到穿越中间环立即报错停止；
- `crossing = "allow"`：直接绘制跨环连带而不发出警告。

## 三环序列与圆心标题 {#three-rings}

仅在相邻环廊之间建立连接（`Inner → Middle` 与 `Middle → Outer`），可以彻底避免跨环干扰并顺利通过 `crossing = "error"` 检查；搭配 `geom_seq_label_circle_center()` 即可在最内环中心稳妥放置居中标题。

{{example:circular-three-rings}}

> **数据与操作延伸阅读**：[序列布局、窗口与分组](multi-sequence-layout.md)、[定量轨带](tracks.md)、[标度作用域](scale-scope.md)。

前往[三环质粒演进旗舰图](case-circular-rings.md)查看真实质粒谱系（`pUC19 → pBluescript II SK(+) → pcDNA3.1(+)`）的完整构图，或继续阅读[阅读密集质粒图谱](circular-density.md)。
