把[弦图](chord.md)中的 A 和 B 放到平行的行上，沿直线坐标轴比较位置。

## 在两行骨架上找到一对区间 {#draw}

`coord_collinear()` 让每条参考各占一行。A 延伸到 100 bp，B 到 80 bp。沿带从 A 的 20–40 bp 找到 B 的 30–50 bp。

{{example:views-collinear}}

## 加入一对较窄的区间 {#adapt}

第二行把 A 的 70–75 bp 连到 B 的 10–15 bp。它在两条参考上各占 6 个碱基，所以比第一条带窄。

{{example:first-collinear}}

## 阅读跨行关系 {#neighbours}

[四基因组案例](case-collinear.md)分别用两个图层处理相邻行和跨行关系。沿绕至外侧的连带回到两端各自的骨架。如果翻转或移走某一行，用参考标识和刻度重新定位每个端点。

可以对比[等长显示](multi-sequence-layout.md#length)，再将这些匹配放到[径向辐条](radial-synteny.md)上阅读。
