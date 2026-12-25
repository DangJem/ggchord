如何在同一幅出版级图谱里兼顾真实的进化空位、定量香农保守度、4.3 比特序列标识与柔和生化残基配色？先直接浏览下方完整的 **60 列查尔酮合酶（CHS）催化核心比对成图**，再按构图层次逐一拆解。

{{figure:case-grid}}

**快速读图路线：** 沿上下两个 `30` 列折行块通读 `inst/extdata/tutorial/protein-aligned.fasta` 的第 **`306–365`** 列。先看第 `306–307` 列七条被子植物相对蕨类外群 `Equisetum CHSY` 的真实缺失空位，再定位始于 `His303`（第 `319` 列）的极度保守催化组氨酸基序 **`HPGGPAILDQVE`**，最后对照底部离散色条确认 **`Asn336`**（第 `352` 列）活性中心。

## 计算逐列香农保守度与催化基序轨带 {#inputs}

通过 `alignment_cells()` 展开跨越蕨类（*Equisetum*）与被子植物（*Ipomoea* 等）的八条 CHS 同源蛋白，再由 `alignment_statistics()` 计算精确香农熵并按 `log2(20)` 归一化为百分比保守度。

{{step:case-grid:source}}

## 核心残基矩阵、共有序列与 4.3 比特标识 {#grid-core}

柔和低饱和的生化氨基酸色板让深炭灰字符清晰悦目，`geom_consensus()` 与 `geom_logo(method = "bits")` 整齐叠置在残基方格上方。

{{snippet:case-grid:grid-core}}

## 上下独立作用域的保守度与催化基序轨带 {#tracks-layout}

每个 `30` 列折行块（`columns_per_line = 30`）上下各挂载一条独立轨带：上方为连续香农保守度渐变柱条（`tracks = "conservation"`），下方为离散催化位点色条（`tracks = "motif"`），二者经 `scale_for()` 彻底隔离。

{{snippet:case-grid:tracks-layout}}

## 完整可复现代码与成图 {#complete}

{{example:case-grid}}
