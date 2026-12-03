筛选记录和改变线段外观都可提高点图可读性，其中筛选会改变图中包含的观测集合。

## 先数原始线段 {#before}

这对序列的[原始 BLAST 文件](evidence-operations.md#validate)记录了七条 HSP。教学数据集 `ribbon_data_example` 从中保留三条，比对长度依次为 24,856、4,412 和 302 列。先观察这三条线段。比对长度按列计数，含有缺口时，单条参考上的跨度可能与列数不同。

{{example:dotplot-pair}}

## 按记录筛选，再映射两个测量值 {#after}

本例保留长度至少为 1,000 个比对列的记录，筛选后剩两条。颜色映射测得的一致性百分比，线宽映射比对长度。原来目标序列 403 bp 附近的短线消失，因为其源记录已被筛去。

{{example:dotplot-length-filter}}

## 保持每条原始 HSP 的独立性 {#summaries}

合并或分箱的区间可能同时包住多条匹配及其间隙。Dotplot 要求输入原始 HSP，两端均为完整参考范围内按升序给出的整数区间。汇总区间可用于连带或统计视图。保留原始表绘制[比对矩阵](dotplot-matrix.md)；同时需要汇总时，可查看[汇总与来源](evidence-operations.md)。
