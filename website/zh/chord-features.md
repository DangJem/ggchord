一枚基因箭头同时编码了两项信息：箭身跨度对应记录中的 `start..end` 区间，箭头指向表示真实生物链 `strand`（`+` 或 `-`）。在真实基因组上，正负链编码区经常在同一区段重叠，需要按毫米距离分道排布，而不触动任何一个碱基坐标。

## 将重叠的正负链基因分离到不同轨道 {#lanes}

每条特征记录提供 `seq_id`、升序闭区间（`start <= end`）和 `strand`。下例中，A 上 `65–80 bp` 的负链基因与 `60–75 bp` 的正链基因在 `65–75` 处重叠。使用 **`position_lanes_strand()`** 后，正链基因排在圆弧外侧（`positive` 侧），负链基因排在内侧（`negative` 侧），两端仍沿径向精准对准各自刻度。

{{example:chord-gene-lanes}}

## 进阶实战：三条真实噬菌体基因组弦图 {#compare}

现在把骨架排序、正负链分道与独立配色标度整合到一起，用 `genome_comparison_example` 中的三条完整噬菌体基因组（`MT108731.1`、`MT118296.1`、`OQ646790.1`）绘制一张贴近科研实战的中等规模弦图：

1. 筛选较长的 CDS（`>= 1200 bp`）与较强的 BLAST 比对（`identity_pct >= 85`）。
2. 先绘连带再绘骨架与基因，确保同源连带不会遮盖序列箭头与编码区。
3. 分别为基因层与连带层命名 `id = "genes"` 和 `id = "hits"`，通过两次 `scale_for()` 让离散的链方向填色与连续的一致性填色互不冲突。
4. 用 `label_fixed(orientation = "tangent", offset = 5)` 将序列名称沿圆弧切线放在外侧，并启用 `coord_chord(fit = "labels")` 防止裁切。

{{example:chord-intermediate}}

可以看到，这份中等规模示例无缝衔接了两序列教学图与四基因组[弦图旗舰案例](case-chord.md)——底层机制完全一致，只是进一步加入了更多基因组与精修标注。

> **数据与操作延伸阅读：** [特征排布与标签绑定](annotations.md)、[用 `shape_spec()` 定制特征形状](feature-shapes.md)以及[局部标度作用域](scale-scope.md)。

下一节：在[高密连线聚合、序列分组与自动排布](chord-density.md)中学习自动排序、连带聚合、密度统计与支系分组括线。
