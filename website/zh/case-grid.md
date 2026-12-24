本旗舰序列网格案例展示真实植物**查尔酮合酶（CHS）**蛋白质多序列比对的第 **306–365** 列（`inst/extdata/tutorial/protein-aligned.fasta`，Biopython 教学数据集），演示 `coord_grid()` 如何将氨基酸生化配色、真实演化缺口、一致序列投票、4.3-bit 蛋白质序列标识、香农保守度柱状轨带与底侧催化基序标尺融为一幅出版级主图。

## 计算逐列保守度与催化基序轨带 {#inputs}

借助 `alignment_cells()` 提取横跨蕨类（*Equisetum*）与被子植物（*Ipomoea* 及近缘物种）的八条 CHS 旁系同源蛋白。注意第 306–307 列：七条被子植物序列相对于蕨类外群 `Equisetum CHSY` 携带真实比对空位（`-`）；其后紧接高度保守的催化组氨酸基序 **`HPGGPAILDQVE`**（始于第 319 列 `His303`）以及围绕第 352 列 **`Asn336`** 的活性位点环。`alignment_statistics()` 计算逐列香农熵，并以 `log2(20)` 归一化为保守度百分比。

{{step:case-grid:source}}

## 完整代码与成图 {#complete}

60 列窗口折排为均衡的两组 30 列块（`columns_per_line = 30`）。柔雅低饱和的氨基酸生化底色确保深炭色残基字母清晰锐利；`scale_for()` 则分别锁定顶部连续保守度渐变与底部离散功能位点色块轨带，互不串扰。

{{example:case-grid}}

> **延伸阅读：** 逐步学习序列网格基础见[普通序列网格与多序列比对](grid-guide.md)、[网格上的轨带、切点与弧线](grid-annotations.md)以及[蛋白质比对、参考点差与序列标识模式](grid-proteins.md)。
