参考全长决定坐标轴延伸到哪里，注释文件描述具体特征位于何处。可按手中记录能回答的问题选取输入。

## 识别注释所属的参考 {#gff3}

随包 GFF3 文件第 7 行是第一条 CDS。可将第九列中的标识符与输出的特征 ID 对照。区间端点、正链和相位 0 均可在原文和输出中找到。

```text
MT108731.1	Genbank	CDS	13064	14554	.	+	0	ID=cds-QIQ63803.1;Dbxref=NCBI_GP:QIQ63803.1;Name=QIQ63803.1;Note=ORF46;gbkey=CDS;product=hypothetical protein;protein_id=QIQ63803.1;transl_table=11
```

{{example:installed-gff}}

试着把这一行读成一句话：这段编码区有自己的蛋白标识，而它在基因组上的地址属于 MT108731.1。同一条参考上，其他编码区可以使用其他蛋白标识。如果横轴还要画到最后一个编码区以外，就需要从参考记录里取得全长。下面用一条短质粒的 FASTA 展示这另一项工作。

## 读取完整序列 {#reference}

下面摘出随包 pUC19 FASTA 的标题行和前 16 个碱基。`read_fasta_lengths()` 读取整个文件，指定碱基对为单位后，得到标识 pUC19.dna 和长度 2,686 bp。后续步骤若需要碱基字符，可指定 `keep_sequence = TRUE`。与其他文件连接前请核对标题中的标识符。

```text
>pUC19.dna  (2686 bp)
TCGCGCGTTTCGGTGA
```

```{.r}
library(ggchord)
file <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
read_fasta_lengths(file, sequence_unit = "bp")
```

## 选择能保留来源语义的读取方法 {#formats}

| 来源 | 取出的内容 | 核对事项 |
| --- | --- | --- |
| GFF3 | [特征行](../../man/read_gff3.Rd) | 父级标识、链向与阅读框相位。未知链向保留未知。 |
| GenBank | [序列字典和注释](../../man/read_genbank.Rd) | 通过可选 Biopython 解码器取得 `sequences` 和 `features$annotation`，留意分段位置。 |
| BED | [特征区间](../../man/read_bed.Rd) | 文件中的左闭右开区间转为一基闭区间，BED12 的分块信息继续保留。 |
| VCF | [变异与来源字典](../../man/read_vcf.Rd) | 可选的 VariantAnnotation 读取器保留参考等位跨度和替代等位记录。检查字典中缺失的全长以及未定位记录。 |

将标识与[参考表](data.md#fields)核对，再进入[局部编码窗口](projection.md)或[完整圆图](circular.md)。
