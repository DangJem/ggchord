比对中的“列”是把两个字符串摆在一起比较的位置。若这一列是一个字母，它会占用来源序列上的一个位置；若是缺口，它在比对中仍占一列，却没有相应的来源碱基。从第一个缺口开始，列号和碱基编号就可能错开。下面先读一小段含缺口的比对，再换到已知基因组起点的片段，看一行字母折成两行后怎样找到原来的碱基。

## 在已对齐 FASTA 中找出第一个缺口 {#gap}

下面两行序列仅摘录随包比对的第 338–348 列。代码读取完整文件，显示第一行序列的第 341–345 列。第 343 列为缺口，没有来源位置；第 344 列的 T 对应该片段第 343 个碱基。

```text
>gi|6273285|gb|AF191659.1|AF191
CCTAA-TGATC
>gi|6273287|gb|AF191661.1|AF191
CCTAT-GATCC
```

{{example:alignment-gaps}}

文件提供的是已经对齐的片段。缺少基因组起点和链向时，读取结果标注 `source_scope = "fragment"`。在比对网格中，空位占一列，来源位置为空。若手写完整正向片段的网格，提供 `accver`、`col`、`letter` 和 `alphabet` 即可。截取窗口时要保留读取结果的 `pos`。加上 `geom_alignment_conservation()`，就可以对照每列最高频字母的占比和下方各行的字母。若要沿骨架排布无空位的字符串，用 `as_ggchord_residues()` 为 `geom_residue()` 准备独立的图层表。[已对齐 FASTA 读取说明](../../man/read_aligned_fasta.Rd) · [骨架残基图层](../../man/geom_residue.Rd)。

## 查询换行显示中的一个位置 {#query}

下方 24 个字符来自 `examples/fasta/OQ646790.1.fna`，对应 OQ646790.1 正链第 11,006–11,029 位。给出片段首位的来源坐标和链方向，每 12 列折行，然后测量已注册的图。两次查询使用同一份测量快照。[来源文件与校验和](../../data-raw/website-data-sources.tsv)。

用 `geom_alignment()` 绘制比对行，通过 `coord_alignment(line_width = 12)` 让整个网格每 12 列换行。看第二行的第一个格子，它虽然回到了左边缘，比对列号仍是 13。

{{step:wrapped-position-query:wrapped}}

向测量后的图查询来源碱基 11,018。返回的实例标识会指出它具体在哪一行。完整代码的最后一次查询把该标识传回去，指定要找的就是这份副本。

{{step:wrapped-position-query:instance}}

运行完整查询，最后把返回状态与来源位置、显示实例放在一起核对。

{{example:wrapped-position-query}}

来源碱基 11,018 对应第 13 列，即第二行的首个字符。返回的实例 ID 指向第 13–24 列所在的行。如果只需在数据中查来源位置与列的对应关系，可[查询比对表](../../man/map_alignment_position.Rd)。[查看六面板案例](case-fusion.md)。
