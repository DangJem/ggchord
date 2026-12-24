在快速入门页面中，我们手工输入了序列长度与匹配区间。真实项目往往从磁盘文件起步：FASTA 序列、GFF3 或 GenBank 注释、BLAST 或 PAF 比对，以及 bedGraph 或 BigWig 定量信号。本节介绍 `ggchord` 如何将这些文件直接读入**规范类型表**，让后续绘图代码简洁清晰，远离重复的列名样板。

## 用专用读取器导入标准生物信息文件 {#readers}

`ggchord` 为每种常见生物信息学格式都提供了专用读取器。读取器会校验坐标合法性，将反向的 BLAST/PAF 区间统一规范为升序的一基闭区间（`start <= end`、`start2 <= end2`），把真实生物链方向保存在 `strand` 和 `strand2` 中，并返回带有规范角色类别的数据框：

| 生物信息输入 | 读取函数 | 规范表类型 | 自动携带的结构列 |
| --- | --- | --- | --- |
| 参考序列长度 / FASTA | `read_fasta_lengths(file, seq_unit = "bp")` | `ggchord_seq_df` | `seq_id`、`length`、`seq_unit`、`topology` |
| 基因 / 特征注释 | `read_gff3()` / `read_genbank()` / `read_bed()` | `ggchord_feature_df` | `seq_id`、`start`、`end`、`strand`、`feature_id` |
| 成对比对关系 | `read_blast()` / `read_paf()` / `read_delta()` | `ggchord_link_df` | `seq_id`、`start`、`end`、`seq_id2`、`start2`、`end2`、`strand`、`strand2` |
| 定量信号 | `read_bedgraph()` / `read_bigwig()` | `ggchord_signal_df` | `seq_id`、`start`、`end`、`value` |
| 多序列比对 | `read_aligned_fasta(file, alphabet = "DNA")` | `ggchord_alignment` | 可直接传入 `ggchord(aln)` |

只要表来自 `read_*()` 读取器、`as_ggchord_*()` 准备器，或 `filter_ggchord_links()` 等 `ggchord` 数据操作，图层便会自动识别其结构坐标（常规的 `dplyr::filter()` / `mutate()` 也会保留规范类型；若用 `bind_rows()` 或 `left_join()` 合并多个文件，只需用 `as_ggchord_*()` 包装一次或显式映射结构列即可）。你只需映射**视觉美学属性**，例如 `aes(fill = identity_pct)` 或 `aes(label = seq_id)`。

## 端到端绘制真实 GFF3 与 BLAST 文件 {#real-example}

下面示例使用 `ggchord` 随包附带的两份噬菌体真实文件：`MT108731.1` 的 Prodigal GFF3 注释，以及 `MT108731.1` 与 `MT118296.1` 的 12 列 BLAST outfmt6 比对表。请注意：经过 `read_gff3()` 与 `read_blast()` 读取后，`geom_gene(data = genes)` 和 `geom_link_ribbon(aes(fill = identity_pct), data = hits)` 都不再需要重复书写结构映射。

{{example:fundamentals-real-files}}

各步骤职责边界一目了然：`read_gff3()` 提取编码区，`read_blast()` 规范化反向目标区间，`filter_ggchord_links()` 筛选长度不少于 800 bp 且一致性 `>= 85%` 的比对，最后 `ggchord()` 直接联合投影三张表，无需强行拼接成一张大表。

## 处理普通 data.frame {#plain-frames}

如果你手头已有来自其他 R 包的普通 `data.frame` 或 tibble，有两种同样清晰的做法：

1. **用准备器包装一次**（`as_ggchord_seq()`、`as_ggchord_feature()`、`as_ggchord_link()`），一次性校验单位并打上规范类别标签，后续图层即可省略结构映射。
2. **在 `aes()` 中显式声明结构角色**——既可用具名映射（`aes(seq_id = chrom, length = bp)`），也可用 `ggchord::aes()` 的位置简写（`ggchord(df, aes(chrom, bp))`）。`ggchord` 绝不在无类型普通 `data.frame` 上静默猜测列名，避免表中恰好存在无关 `start` 或 `x` 列时引发隐蔽错误。

> **数据与操作延伸阅读：** 参见[读取序列与注释](import-sequences.md)、[读取比对与关系](import-relations.md)以及[标准数据表](standard-tables.md)。

下一节：在[序列排序、翻转、窗口裁剪与分组](fundamentals-layout.md)中掌握 `layout_sequences()` 的排布控制。
