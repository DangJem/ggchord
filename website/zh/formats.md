拿到文件时，可以先问：“其中一行究竟告诉了我什么？”它可能记录一段基因的位置、一条序列与另一条序列的匹配，也可能是在一个窗口上测得的数值。三种记录都可能含有起点和终点，但它们要交给不同的绘图图层。可以按下表选择读入方式。如果数据已经在 R 里，直接看[最小输入表](data.md)。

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
3. [选择承载数据的图层或标度](layer-grammar.md)。要让读者读懂映射后的值，可查[图例与图例键](legends.md)。[灵活参数](parameters.md)说明怎样将具名值用于某条参考序列或某个显示实例。
4. 在目标物理尺寸下[测量并保存](output.md)。要寻找未显示的观测或核对统计结果，可查阅[来源、诊断与性能](diagnostics.md)。
