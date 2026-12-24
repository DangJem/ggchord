本序列网格旗舰案例可视化了真实植物**查尔酮合酶（CHS）**蛋白质多序列比对（`inst/extdata/tutorial/protein-aligned.fasta`，Biopython 教学数据集）的第 **306–365** 列，完整展示 `coord_grid()` 如何将氨基酸生化调色板、真实演化插入缺失、一致序列投票、4.3 比特蛋白质序列标识、香农保守性柱图与底部催化基序条带融为一体。

## 计算逐列保守性与催化基序轨带 {#inputs}

用 `alignment_cells()` 提取横跨蕨类（*Equisetum*）与被子植物（*Ipomoea* 及近缘类群）的八条 CHS 同源蛋白。留意第 306–307 列：七条被子植物序列相对蕨类外群 `Equisetum CHSY` 携带真实比对缺口（`-`），其后紧接高度保守的催化组氨酸基序 **`HPGGPAILDQVE`**（起自第 319 列 `His303`）以及围绕 **`Asn336`**（第 352 列）的催化天冬酰胺环。`alignment_statistics()` 计算每列精确香农熵，并除以 `log2(20)` 归一化为保守百分比。

{{step:case-grid:source}}

## 核心比对矩阵、一致序列与 4.3 比特序列标识 {#grid-core}

柔和低饱和的生化氨基酸色板让深炭色字母始终清晰可辨，`geom_consensus()` 与 `geom_logo(method = "bits")` 则整齐叠放在比对单元格上方。

{{snippet:case-grid:grid-core}}

## 独立作用域的保守性与催化基序轨带 {#tracks-layout}

在每个 30 列折行区块（`columns_per_line = 30`）的上下两侧挂载两条独立轨带：顶部为连续香农保守性渐变柱（`tracks = "conservation"`），底部为离散催化位点色带（`tracks = "motif"`），通过 `scale_for()` 各自拥有独立标度与图例。

{{snippet:case-grid:tracks-layout}}

## 完整代码与成图 {#complete}

{{example:case-grid}}

> **延伸阅读：** 循序掌握网格各积木见[普通序列网格与多序列比对](grid-guide.md)、[网格上的轨带、切点与弧线](grid-annotations.md)以及[蛋白质比对、参考点差与序列标识模式](grid-proteins.md)。
