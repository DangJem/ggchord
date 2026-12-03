MT108731.1 → MT118296.1 这对参考在[原始 BLAST 表](evidence-operations.md#validate)中有七条 HSP。教学数据集 `ribbon_data_example` 为这对参考保留三条。把它们先画成区间、再画成点，比较每种画法能读出哪些信息。

## 保留两端的区间跨度 {#intervals}

先沿一条弦图连带找到两段弧。查询区间的两端为 26,298 和 51,139 bp，目标区间为 7,121 和 31,959 bp。选择记录时，需将两个参考标识和四个区间边界作为整行保留。

{{example:first-chord}}

再将这三条记录画在平行骨架上，便于比较。最短的连带在两条参考上各覆盖 302 个碱基。区间边界按升序提供，生物学方向由链字段保存。

{{example:paired-ribbons}}

## 连接同一组观测的中点 {#points}

分别计算两端区间的起止均值，向下取整得到碱基位置。`geom_link_line()` 读取 `qpos` 和 `spos`。每条连线在两端各定位一个点。如果还需要查阅跨度，应保留原始 HSP 表。

{{example:link-midpoints}}

下一页介绍[标签、填色和图例](styling.md)。对于重复显示的参考，可分别[选定连接两端的显示实例](multi-sequence-layout.md#instances)。
