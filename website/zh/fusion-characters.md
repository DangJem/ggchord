一条参考序列有几万个碱基，怎样读出其中的几个？先在全长骨架上找到目标区间，再把这段移到独立的详图里逐个读出。这里从全长 57,367 bp 的参考序列 OQ646790.1 放大到第 11,014–11,021 个碱基。

## 读入含有实际碱基的参考序列 {#register}

包内的 `genome_comparison_example$sequences` 保存了 OQ646790.1 的完整 DNA 序列。保留 `sequence` 列，并将字母表声明为 `"DNA"`，详图才能从参考序列中读出对应的碱基。下面的摘要只打印标识、长度、单位和字母表。

{{step:fusion-character-window:source}}

如果用自己的 FASTA，可调用 [`read_fasta_lengths()`](../../man/read_fasta_lengths.Rd)，同时设置 `sequence_unit = "bp"` 和 `keep_sequence = TRUE`。

## 用骨架画出全长参考序列 {#overview}

总览只画一条骨架和一条碱基对刻度。在这个尺度下，刻度用于判断窗口在整条参考序列中的位置。单个碱基留到详图中读。

{{step:fusion-character-window:overview}}

## 按参考序列坐标选取短窗口 {#zoom}

选择 OQ646790.1 上的第 11,014 至 11,021 个碱基，首尾都算，共八个。这段窗口靠近正链 CDS WGH15551.1 的开头，该 CDS 从第 11,006 个碱基开始。把参考序列的原始标识和坐标交给 Fusion。[在六面板案例中查看同一段 CDS](case-fusion.md#inputs)。

{{step:fusion-character-window:window}}

## 运行完整示例 {#complete}

`fusion_magnify_auto()` 在骨架上定位区间，再从已保存的参考序列中取出相应碱基。指定 `level = "residue"` 和单列布局后，详图出现在全长总览下方。连接带从略过 10,000 bp 刻度的目标区间引出。详图从左到右读作 **ATCCAAGG**。刻度标签交错排成两行，每个字母都可以对照它在参考序列上的位置。

{{example:fusion-character-window}}

## 根据输入和空间选择放大层级 {#fit}

如果希望根据可用空间决定显示字符还是特征，可以用 `level = "auto"`。只有参考序列的标识和区间端点，无法得到区间内的碱基。如果起点是一份已有的比对，可[登记比对列及其来源位置](residue-positions.md)，并保留空位。要把字母直接排在骨架旁，可用 [`geom_residue()`](../../man/geom_residue.Rd)。
