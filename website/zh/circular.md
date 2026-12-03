教学参考 R 全长 100 bp。在圆上，第 100 个碱基与第 1 个相邻。一行数据就能画出这条骨架。

## 绘制骨架并辨认方向 {#draw}

参考表给出名称和全长。按 `coord_circular()` 的默认方向，第 1 个碱基位于十二点钟方向。顺时针读刻度，依次可见 25、50 和 75 bp。

{{example:puc-backbone}}

## 保持原点位置，叠加注释 {#adapt}

第二个表给 R 添加两个基因。正链箭头从 12 指向 40 bp，负链箭头从 55 指回 32 bp。两个区间有重叠，将它们分道画在圈内，便于辨认各自的箭头。

{{example:first-circular}}

接着[阅读跨原点特征区间](circular-intervals.md)，也可在[pUC19 完整图](case-circular.md)中查找某条注释。
