要选读取函数，可以对照手头的一行文件记录与下方示例。要追踪图中的数值，可沿第二节的小表示例，从原始坐标一直查到显示图层。

<a id="inputs"></a>

## 按文件内的记录选择读取方法 {#inputs}

| 输入 | 能提供的内容 | 对应说明 |
| --- | --- | --- |
| FASTA、GFF3、GenBank、BED、VCF | 完整参考序列、注释片段或变异的源位置 | [读取序列与注释](import-sequences.md) |
| BLAST、PAF、BEDPE、chain、delta、成员表 | 成对区间、比对块或成员归属 | [读取比对与关系](import-relations.md) |
| bedGraph、BigWig、待计数区间 | 实测值或供窗口统计使用的区间 | [读取信号与窗口统计](import-signals.md) |
| 已对齐 FASTA、登记的字符、CDS 注释 | 比对列及其源位置，或蛋白到基因组的坐标对应 | [字符位置](residue-positions.md) · [投影](projection.md) |

<span id="reader-results"></span>
<a id="results"></a>

## 沿一条记录查到图形 {#results}

1. [识别所需表格](data.md)并确认其[坐标单位和身份](coordinates-identity.md)。将一个已知端点与原文件核对。
2. [核验和筛选证据](evidence-operations.md)；如果关心某个局部区域，再[切窗或投影残基](projection.md)。
3. [选择承载数据的图层或标度](layer-grammar.md)。[灵活参数](parameters.md)说明具名值怎样匹配某条参考或某个显示实例。
4. 在目标物理尺寸下[测量并保存](output.md)。要寻找未显示的观测或核对统计结果，可查阅[来源、诊断与性能](diagnostics.md)。
