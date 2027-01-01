如何将左侧的外部 `ggplot2` 系统发育树、中间的多序列 `ggchord` 基因簇共线性图与右侧的离散行 `ggplot2` 基因属性热图拼接在同一画布中，并保证每个物种所在行共享完全一致的物理垂直中心？本 **R2** 实战案例基于五个真菌 burnettramic acid（`bua`）生物合成基因簇（`clinker` MIT；Gilchrist & Chooi 2021），演示 `layout_fusion_grid(align_rows = ...)` 的跨面板行对齐能力。

{{figure:practice-phylo-cluster-fusion}}

## 系统发育顺序与蛋白长度汇总 {#inputs}

五个真菌基因簇（*A. burnettii*、*A. alliaceus*、*A. mulundensis*、*A. versicolor* 与 *P. vexata*）按核心同源蛋白相似度自上而下排序，据此构造面板 A 的直角系统树线段坐标（`y = 5..1`）以及面板 C 的八个核心家族 `log10(aa_len)` 存在与长度矩阵（缺失或超出拼接骨架范围的同源基因保留为 `NA`）。

{{step:practice-phylo-cluster-fusion:inputs}}

## 跨面板物理行中心对齐 {#plot}

`layout_fusion_grid(align_rows = list(c("clusters", "tree", "heat")))` 会直接测量水平 `coord_collinear()` 参考面板（`clusters`）每条序列基线的物理毫米纵坐标，自动协调带有倾斜 x 轴刻度标签面板的上下边距，将热图面板（`heat`）的离散 `y` 轴顺序与 `rev(seqs)` 对齐，并将两个外部 `ggplot2` 面板（`tree` 与 `heat`）锁定到完全一致的行中心位置；同时 `guides = "collect"` 将三组图例统一排布于底部。

## 复现声明 {#reproduction}

- **复现等级**：`R2`（基于 `clinker/examples/` 中五份 MIT 许可真菌 GenBank 记录直接提取蛋白长度与成对同源相似度）。
- **坐标域**：面板 A 为连续系统树距离（`tree`），面板 B 为 1-based 闭区间基因组坐标（`clusters`，`domain_type = "cell"`），面板 C 为离散物种 × 基因家族矩阵（`heat`），通过 `layout_fusion_grid(align_rows = ...)` 在物理毫米坐标系中融合对齐。
- **相关指南**：[真菌 burnettramic acid 生物合成基因簇比较](practice-bgc-clusters.md)、[融合多面板布局](fusion.md)与[标度与图例](scale-scope.md)。

## 完整代码与成图 {#complete}

{{example:practice-phylo-cluster-fusion}}
