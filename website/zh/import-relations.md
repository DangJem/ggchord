先辨明一行是两个位置的对应、一条局部比对，还是某个家族的一个成员。这三类记录能为作图提供的证据不同。

## 检查第一条 BLAST 比对 {#alignments}

随包 BLAST 表第一行依次给出两端标识、百分比一致性、比对长度、错配数、缺口开启数、查询端点、目标端点、E 值和比特得分。查询区间为 MT108731.1 的 26,298–51,139 bp，目标区间为 MT118296.1 的 7,121–31,959 bp。第三列的一致性为 98.612%。

```text
MT108731.1	MT118296.1	98.612	24856	314	25	26298	51139	7121	31959	0.0	43960
```

{{example:installed-blast}}

输出里的这一行已经给出连带两端各自需要的区间。记录中的比对长度是 24,856 列；若用查询端终点减起点再加一，得到的跨度则是 24,842 个碱基。比对中可以有缺口，因此列数和任意一端的碱基数并不一定相同。读图或筛选时要选与问题对应的那个量。

## 区分链向和有序坐标 {#reverse}

PAF 的前五列给出查询标识、长度、端点和相对链方向，接着四列描述目标。下面是第一条记录的 12 个必填字段，省略了后续的可选标签。可将负号与目标的原始端点和读取结果对照。

```text
BVI_023A	19600	1727	11139	-	Cflag_017A	21485	7862	17357	9214	9560	60
```

{{example:reader-reverse-paf}}

原文件中目标端边界 7,862、17,357 转成一基闭区间 7,863 至 17,357，负链信息继续保留。将单条 HSP 传给[比对点图](dotplot.md)。读取 [chain](../../man/read_chain.Rd)、[MAF](../../man/read_maf.Rd) 与 [delta](../../man/read_delta.Rd) 会返回 `ggchord_import` 集合（`$links`、`$alignments`、`$sequences`、`$report`）。chain 与 MAF 读取器需要 Biopython，delta 读取器需要 MUMmer 的 `show-coords` 可执行程序。若文件中已经逐行成对记录区间，[BEDPE](../../man/read_bedpe.Rd) 能保留这种配对。

## 读取全基因组 chain、MAF 与 MUMmer delta 比对 {#genome-alignments}

{{example:import-genome-alignments}}

## 建立配对前先检查成员关系 {#members}

一行原文给出组 1166 及其四个植物特征 ID。读取后每个成员各占一行，来源均为文件第 1 行。要将成员画成一对对连接，还需要各特征的位置和选择连接对象的规则。

```text
1166	AT1G50920	AT1G10300	AT1G80770	AT3G23860
```

{{example:installed-members}}

[验证与汇总证据](evidence-operations.md) · [连接区间与位点](multi-sequence-links.md)
