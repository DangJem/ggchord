质粒、细菌染色体和细胞器基因组没有物理末端：第 `L` 位碱基直接首尾相连回第 `1` 位。`coord_circular()` 将单条参考闭合为连续的 360° 圆环（或将多条参考排成同心多环），同时完整保持 `1..L` 坐标并原生支持跨原点衔接的特征。

## 绘制并定向圆环骨架 {#draw}

在参考表中登记分子名称与全长。默认情况下，`coord_circular()` 将第 `1` 位放在 12 点钟位置，并按顺时针递增刻度。

{{example:puc-backbone}}

## 在不改坐标的前提下分道排布重叠特征 {#adapt}

在 R 上加入两个局部重叠的基因：12–40 bp 的正链箭头与 32–55 bp 的负链箭头。`position_lanes()` 在圆环内侧将两者分置到不同同心车道，使 32–40 bp 在径向上严格对齐。

{{example:first-circular}}

分道仅在毫米空间调整径向偏移，两支箭头的起止位置始终对应各自的真实碱基坐标。

接下来可以继续学习[跨原点区间特征](circular-intervals.md)、[引物位点与酶切边界](circular-cuts.md)、[高密度质粒图谱排布](circular-density.md)以及[多环环形比较](circular-rings.md)。

> **数据与操作延伸阅读**：[使用 `shape_spec()` 定制特征形状](feature-shapes.md)、[特征排布与标签绑定](annotations.md)、[定量轨带](tracks.md)。

## 旗舰图 {#flagships}

同时浏览 `coord_circular()` 的两种核心场景：高密度单环 [pETDuet-1 质粒图](plasmid-duet.md)、入门型 [pUC19 教学图](case-circular.md)，以及同心[三环质粒演进旗舰图](case-circular-rings.md)。

{{flagships:circular}}
