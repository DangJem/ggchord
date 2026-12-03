参考全长决定坐标轴延伸到哪里，注释文件描述具体特征位于何处。可按手中记录能回答的问题选取输入。

## 识别注释所属的参考 {#gff3}

读取随包 GFF3 并查看 CDS 行。这里的参考为 MT108731.1；13,064 至 14,554 bp 的 CDS 记录了标识 cds-QIQ63803.1 和正链。处理分段 CDS 时应保留标识、阅读框相位和各段归属。

{{example:installed-gff}}

## 读取完整序列 {#reference}

`read_fasta_lengths()` 从 FASTA 读取序列名称并统计字符长度。若后续详图需要真实字母，设置 `keep_sequence = TRUE`。随包 pUC19 FASTA 有 2,686 个碱基；与其他文件中的名称对应时，要同时核对文件头和长度。

```{.r}
library(ggchord)
file <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
read_fasta_lengths(file)
```

## 选择能保留来源语义的读取方法 {#formats}

| 来源 | 取出的内容 | 核对事项 |
| --- | --- | --- |
| GFF3 | [特征行](../../man/read_gff3.Rd) | 父级标识、链向与阅读框相位。未知链向保留未知。 |
| GenBank | [序列字典和注释](../../man/read_genbank.Rd) | 通过可选 Biopython 解码器取得 `sequences` 和 `features$annotation`，留意分段位置。 |
| BED | [特征区间](../../man/read_bed.Rd) | 文件中的左闭右开区间转为一基闭区间，BED12 的分块信息继续保留。 |
| VCF | [变异与来源字典](../../man/read_vcf.Rd) | 可选的 VariantAnnotation 读取器保留参考等位跨度和替代等位记录。检查字典中缺失的全长以及未定位记录。 |

将标识与[参考表](data.md#fields)核对，再进入[局部编码窗口](projection.md)或[完整圆图](circular.md)。
