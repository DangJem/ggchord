GC 百分比本身就是测量值；HSP 提供可用于计算覆盖率的区间。先分清文件中的一行属于哪一种。

## 读取实测窗口的边界 {#coordinates}

轨道标题注明测量值为 GC 百分比。对照第一条数据与读取结果，文件从 0 开始计数且不含右端点，因此绘图区间是含两端的 1–100 bp，数值为 60%。

```text
track type=bedGraph name="pUC19 GC (%)"
pUC19	0	100	60
```

{{example:installed-signal}}

## 绘制实测信号 {#display}

绘制覆盖整个区间的柱时，中点映射到 `x`，闭区间长度映射到 `width`，实测值映射到 `y`。连续色带则把实测值映射到 `fill`。在数值轴或色键上注明单位。[共享轨带](tracks.md)示范折线与柱如何使用同一数值标度。BigWig 通过[可选的 rtracklayer 读取器](../../man/read_bigwig.Rd)得到相同的核心字段。文件里缺少的区间可能原本就没有测量值。

## 根据实测区间计算覆盖率 {#coverage}

参考序列 A 长 15 bp。区间 2–6 和 5–9 合起来覆盖第 2 至 9 位，所以窗口 1–10 有 8 个不同的碱基被覆盖，覆盖比例为 8/10。区间 12–14 在末窗 11–15 中覆盖 3 个碱基，比例为 3/5。

{{example:coverage-pair}}

## 在同一标度上比较目标序列 {#domains}

把上面三个区间的目标标为 B，再为目标 C 添加一个 1–3 bp 的区间，按目标分别作图。在相同的 0–1 刻度上，B 在两个窗口的覆盖比例为 0.8 和 0.6，C 为 0.3 和 0。

{{example:coverage-facets}}

## 查验分母和贡献记录 {#members}

在指定图层的统计结果中查看 `covered`、`denominator` 和 `source_rows`。第 1、2 行共同形成首窗的 8/10，第 3 行形成末窗的 3/5。若要统计重复覆盖的次数，可查看平均深度。

{{example:window-members}}

[追踪五个阶段](diagnostics.md) · [选择实际输出尺寸](output.md)
