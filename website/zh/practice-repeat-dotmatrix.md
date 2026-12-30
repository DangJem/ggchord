如何将串联重复与倒位重复阵列呈现为连续的逐窗口相似度热图，而非离散的精确匹配点或比对线段？本 **R2** 实战案例基于随包真实 `pUC19` 序列（`inst/extdata/tutorial/pUC19.fna`）计算 100 bp 规范 7-mer Jaccard 相似度矩阵，并在 `coord_dotplot()` 上用 `geom_dotplot_rect()` 直接投影每个双区间矩形单元（参考 `ModDotPlot` 与 `StainedGlass` 风格）。

{{figure:practice-repeat-dotmatrix}}

## 逐窗口 k-mer 相似度矩阵 {#inputs}

脚本从原样 `pUC19` 序列（`1..400 bp`）出发，构建一个 `2,400-bp` 测试位点：包含三个正向串联拷贝（点突变分歧度分别为 `0%`、`4%`、`10%`）与一个 `5%` 分歧的倒位拷贝，两侧以唯一 `pUC19` 序列为侧翼。对所有非重叠 `100-bp` 窗口两两计算链无关的规范 7-mer Jaccard 相似度（`0–100%`）。

{{step:practice-repeat-dotmatrix:inputs}}

## 在 `coord_dotplot()` 上投影双区间矩形 {#plot}

`geom_dotplot_rect()` 消费查询轴上的 `(seq_id, start, end)` 与目标轴上的 `(seq_id2, start2, end2)`，无需提供链向或 HSP 方向列即可无缝投影填充矩形。正向串联重复表现为平行于主对角线的副对角带，而倒位重复（`1,601–2,000 bp`）呈现为清晰的正交反对角带。

## 复现声明 {#reproduction}

- **复现等级**：`R2`（基于 `inst/extdata/tutorial/pUC19.fna` 真实 `pUC19` 序列片段构建的受控串联与倒位重复基准，采用 `ModDotPlot` / `StainedGlass` 窗口矩阵语义）。
- **坐标域**：一基闭区间 `bp`（`100-bp` 非重叠窗口）。
- **相关指南**：[序列点阵图](dotplot.md)、[点阵图证据](dotplot-evidence.md)与[点阵图矩阵](dotplot-matrix.md)。

## 完整代码与成图 {#complete}

{{example:practice-repeat-dotmatrix}}
