如何在无油樟（*Amborella trichopoda*）、葡萄（*Vitis vinifera*）与鹅掌楸（*Liriodendron chinense*）三个被子植物谱系之间追踪古老的全基因组三倍化事件，同时保真倒位区段方向并在直线与环形视图之间共享同一份数据？本 **R1** 实战案例复现源自 `RIdeogram`（Artistic-2.0）的三物种宏共线性比较，其生物学来源为 Chen 等人（*Nature Plants* 2019，DOI `10.1038/s41477-018-0323-6`）。

{{figure:practice-ternary-synteny}}

## 源数据与坐标契约 {#inputs}

随包文件 `inst/extdata/practice/rideogram_ternary_karyotype.tsv.gz` 与 `rideogram_ternary_synteny.tsv.gz` 原样保留了全部 138 条染色体/骨架（`100` 条无油樟骨架、`19` 条葡萄染色体、`19` 条鹅掌楸染色体）以及 `bp` 坐标下的全部 `590` 个共线块。数据整理时须完成两项关键核验：

- **核对互换的坐标列**：`RIdeogram` 的 `synteny_ternary_comparison` 表将 `Species_1` 的区间存于 `Start_2`/`End_2`，将 `Species_2` 的区间存于 `Start_1`/`End_1`；若反向映射，区间端点会超出参考染色体长度。
- **保真倒位方向**：`Start > End` 的区段（查询端 `225` 条、目标端 `101` 条）按一基闭区间升序 `[start, end]` 规范化，同时将真实方向完整保留在 `strand` 与 `strand2` 中。

{{step:practice-ternary-synteny:inputs}}

## 直线三行与环形弦图双视图 {#views}

左图使用 `seq_groups("species")` 在 `coord_collinear(axis = "x", align = "center")` 上按物种分组排列，将柔和灰色背景共线带置于底层，突出显示追踪保守祖先区段（`Amb_scf7` 对应葡萄 `6`/`8`/`13` 号染色体及鹅掌楸 `10`/`14` 号染色体）的 `11` 条红色高亮带。右图直接将同一份规范表投影到 `coord_chord()`，同时展现全部三对物种之间的共线联系。

{{snippet:practice-ternary-synteny:linear}}

## 复现声明 {#reproduction}

- **复现等级**：`R1`（`RIdeogram` v0.2.2 原始可重跑示例表，Artistic-2.0；生物学出处 Chen et al., *Nature Plants* 2019）。
- **坐标域**：一基闭区间 `bp`；仅展示参与 `590` 个共线块的参考序列，并保持各自完整参考长度。
- **相关指南**：[共线性图](collinear.md)、[弦图](chord.md)与 [Fusion 多视图组合](fusion.md)。

## 完整代码与成图 {#complete}

{{example:practice-ternary-synteny}}
