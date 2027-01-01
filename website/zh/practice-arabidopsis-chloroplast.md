如何完整绘制植物四分体叶绿体基因组（`LSC`、`IRb`、`SSC`、`IRa`），同时呈现按光合功能模块着色的正反链基因、同心 `1 kb` GC 含量与 GC 偏斜率定量轨带以及环内 `IRb`-`IRa` 反向重复连接带？本 **R1** 实战案例直接基于 NCBI RefSeq `NC_000932.1`（`154,478 bp`，公有领域）构建完整的拟南芥质体图谱。

{{figure:practice-arabidopsis-chloroplast}}

## 四分体结构与 `1 kb` 序列组成 {#inputs}

基于 `NC_000932.1` 完整序列与 GenBank 注释，该 `154,478 bp` 环状基因组精确划分为大单拷贝区（`LSC`，`1`-`84,170 bp`）、反向重复区 B（`IRb`，`84,171`-`110,434 bp`）、小单拷贝区（`SSC`，`110,435`-`128,214 bp`）与反向重复区 A（`IRa`，`128,215`-`154,478 bp`），配套 `122` 个叶绿体基因注释及 `155` 个不重叠 `1 kb` 窗口的 GC 偏差（相对全长均值 `36.3%`）和 GC 偏斜率 `(G - C) / (G + C)`。

{{step:practice-arabidopsis-chloroplast:inputs}}

## 同心基因环、定量轨带与反向重复连接带 {#plot}

`geom_seq_region()` 在主环上标注四个四分体区段，两组按链分离的 `geom_gene()` 图层（`position_offset(4.2)` 与 `position_offset(-4.2)`）通过 `scale_for(..., layers = c("cp_genes_plus", "cp_genes_minus"))` 在 `+` 链与 `-` 链间共享同一功能模块色板；主环内侧由 `geom_track_area()` 凸显 `IRb` 与 `IRa` 内对称的高 GC rRNA 操纵子峰，由 `geom_track_col(bounds = "clip")` 呈现正负 GC 偏斜率，并由 `geom_link_ribbon(..., position = position_offset_ends(offset = -24, offset2 = -24))` 在环心连接精确的 `26,264 bp` 反向重复对。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（基因坐标、反向重复边界与 `1 kb` GC% / GC 偏斜率均直接由 NCBI RefSeq `NC_000932.1`［公有领域］原始序列计算得到；Sato et al. 1999 *DNA Research* 6:283-290）。
- **坐标域**：1-based 闭区间环形基因组坐标（`domain_type = "cell"`，`154,478 bp`，通过 `coord_circular(start_angle = 0)` 从 12 点钟方向起算）。
- **相关指南**：[人类线粒体基因组（rCRS）](practice-human-mtdna.md)、[环形图谱](circular.md)与[标度与图例](scale-scope.md)。

## 完整代码与成图 {#complete}

{{example:practice-arabidopsis-chloroplast}}
