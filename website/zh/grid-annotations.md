由于 `coord_grid()` 中每个单元格同时保留比对列号 `column` 与真实的 1 基源残基位置 `pos`，你可以直接在残基比对矩阵上叠加定量列轨带、源坐标基序框、碱基间酶切边界以及分子内配对弧线。

## 列轨带、源坐标基序框、切点与配对弧线 {#overlays}

将比对对象直接传入 `ggchord(aln)`。矩阵上方，`alignment_statistics()` 计算每列非缺口占比并绘制为顶部柱形轨带（`geom_track_col()`）。矩阵内部同时展示了两种坐标空间的三类叠加层：

- **源坐标空间基序高亮（`coord_space = "source"`）**：`geom_feature()` 框出 `Mut2` 的第 `3..6` 号源碱基（`AA-TC`）；注意青色方框自动跨越了 `Mut2` 在第 5 列的内部缺口！
- **列坐标空间酶切边界（`coord_space = "column"`）**：`geom_cuts()` 在 `Ref` 的第 2 列与第 6 列之间标出交错切口。
- **列坐标空间配对弧线（`route = "arc"`）**：`geom_link_line()` 用一条简洁的分子内弧线连接 `Ref` 的第 2 列与第 7 列。

{{example:grid-cuts-arcs}}

## 如何选用 `coord_space = "column"` 与 `"source"` {#spaces}

网格上的叠加图层（`geom_feature()`、`geom_gene()`、`geom_primer()`、`geom_site()`、`geom_cuts()`、`geom_link_line()`、`geom_link_ribbon()`）均支持显式选择两种坐标空间：

- **`coord_space = "column"`** 直接按离散比对列号定位——适合一致性基序、跨序列二级结构或按列计算的统计量。
- **`coord_space = "source"`** 按序列自身不含缺口的 1 基源坐标（`pos`）定位，并自动跨过内部比对缺口准确投影。

分子内弧线（`route = "arc"`）连接同一折行块内的两个位置；跨行直线或曲线连接同一块内的不同行。跨折行块的连接会主动报错，绝不在断行处绘制具有误导性的断线。

> **数据与操作延伸阅读：** [定量轨带](tracks.md)以及[局部标度作用域](scale-scope.md)。

下一节：在[蛋白质比对、参考点差与序列标识模式](grid-proteins.md)中学习 20 种氨基酸比对、参考点差模式与序列标识高度标度。
