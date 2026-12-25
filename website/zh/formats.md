**数据与操作**是**绘图指南**的配套参考版块。每当问题跨越多个坐标系时——无论是把外部文件读入标准表、操作区间与序列、掌握共用的图层/标度/布局/轨带机制，还是测量与导出最终图形——都可以直接查阅本版块。

先根据手头的数据或流程定位入口。若观测数据已在 R 中，可直接跳转到[最小输入表](data.md)或[标准科学数据表](standard-tables.md)。

<a id="inputs"></a>

## 按文件记录的证据类型选择读取函数 {#inputs}

| 输入格式 | 可提供的信息 | 延伸阅读 |
| --- | --- | --- |
| FASTA、GFF3、GenBank、BED、VCF | 完整参考序列、注释区间或来源变异位置 | [读取序列与注释](import-sequences.md) |
| BLAST、PAF、BEDPE、chain、delta、成员关系表 | 区间配对、比对块或分组归属 | [读取比对与关系](import-relations.md) |
| bedGraph、BigWig、待计数的区间输入 | 实测信号值或窗口统计的输入 | [读取信号与窗口统计](import-signals.md) |
| 已比对 FASTA、已注册字符、CDS 注释 | 比对列、对应来源位置或蛋白到基因组的投影关系 | [字符位置](residue-positions.md) · [投影与窗口聚焦](projection.md) |

<span id="reader-results"></span>
<a id="results"></a>

## 沿一条观测记录追踪整幅图形 {#results}

1. **表格与文件读取**：先[识别各类输入表](data.md)并查阅[标准表与字段字典](standard-tables.md)，对照原始文件核对已知端点。
2. **坐标、证据与数据操作**：确认[坐标单位与身份](coordinates-identity.md)，[校验并筛选证据](evidence-operations.md)，按需[聚焦窗口或投影残基](projection.md)，并检查[字符位置](residue-positions.md)。
3. **跨坐标系绘图机制**：掌握[图层语法](layer-grammar.md)、[序列骨架排布](multi-sequence-layout.md)、[特征排布与标签绑定](annotations.md)、[特征几何](feature-shapes.md)、[连接位置与区间](multi-sequence-links.md)、[定量轨道](tracks.md)、[配色与局部标度](styling.md) / [标度作用域](scale-scope.md)、[图例与图例键](legends.md)以及[灵活参数](parameters.md)。
4. **输出、查询与诊断**：按目标物理尺寸[测量与保存](output.md)；若要追溯缺失观测或核查统计结果，参阅[溯源、诊断与性能](diagnostics.md)。
