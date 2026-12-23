这份序列网格旗舰案例展示随包附带的七条真实仙人掌属（*Opuntia*）叶绿体 DNA 比对（`inst/extdata/tutorial/opuntia-aligned.fasta`，Biopython 教学数据集）的第 335–384 列，演示 `coord_grid()` 如何在一幅可发表图形中整合折行残基矩阵、真实空位、简并碱基、一致序列投票、序列标识、列轨带与碱基间切点。

## 检查真实比对的逐列统计 {#inputs}

`alignment_statistics()` 在折行之前统计每一列的观测非空位碱基数、空位数、信息熵与一致字母。留意第 343 列七条序列中有五条带有真实空位，以及第 346 列因 A 与 T 平票而在一致序列行显示为 `+`。

{{step:case-grid:source}}

## 完整代码与成图 {#complete}

这段 50 列窗口被整洁折成两块各 25 列的展示区（`columns_per_line = 25`），每一块都完整重复序列标识、占空率柱轨、残基网格、一致序列行与原始比对列号。

{{example:case-grid}}

> **延伸阅读：** 循序渐进学习网格各组件，请参阅[字符与比对网格](grid-guide.md)与[网格上的轨带、切点与配对弧线](grid-annotations.md)。
