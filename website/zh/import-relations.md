先辨明一行是两个位置的对应、一条局部比对，还是某个家族的一个成员。这三类记录能为作图提供的证据不同。

## 检查第一条 BLAST 比对 {#alignments}

随包 BLAST 表记录 MT108731.1 对 MT118296.1 的局部匹配。首行在查询端为 26,298 至 51,139 bp，在目标端为 7,121 至 31,959 bp，一致性为 98.612%。文件未给出两条参考全长时，应另从完整参考表取得。

{{example:installed-blast}}

## 区分链向和有序坐标 {#reverse}

`read_blast()` 将原始四端点保存在 `source_qstart`、`source_qend`、`source_sstart` 和 `source_send`。用于绘图的两端区间分别按升序排列，方向记录在 `qstrand` 和 `sstrand`。PAF 使用独立方向字段和左闭右开边界。下面查看一份实际 PAF 文件中的第一条负链目标记录。

{{example:reader-reverse-paf}}

原文件中目标端边界 7,862、17,357 转成一基闭区间 7,863 至 17,357，负链信息继续保留。将单条 HSP 传给[比对点图](dotplot.md)。读取 [chain](../../man/read_chain.Rd) 或 [delta](../../man/read_delta.Rd) 后，比对块分别位于 `links$chain` 或 `links$delta`。前者需要 Biopython，后者需要 MUMmer 的 show-coords 可执行程序。若文件中已经逐行成对记录区间，[BEDPE](../../man/read_bedpe.Rd) 能保留这种配对。

## 建立配对前先检查成员关系 {#members}

这份植物数据的第一个组有四个成员。成员表提供特征标识与文件行号。要绘制连接，还需取得各特征位置，并说明选择哪些成员相连。

{{example:installed-members}}

[验证与汇总证据](evidence-operations.md) · [连接区间与位点](multi-sequence-links.md)
