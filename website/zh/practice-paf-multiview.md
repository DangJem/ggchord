如何从三个互补视角——比对对角线、直线共线性带与分箱比对覆盖度——同步检视同一份成对 `PAF` 比对文件，并确保跨面板坐标严格守恒？本 **R1** 实战案例使用 `read_paf()` 直接读取 `inst/extdata/tutorial/emales-pair.paf`（`gggenomes` MIT），借鉴 `pafr` 与 `D-GENIES` 多视图工作流。

{{figure:practice-paf-multiview}}

## `read_paf()` 直接导入与坐标溯源 {#inputs}

`read_paf()` 将原始零基半开 `PAF` 记录转换为一基闭区间端点（`start`、`end`、`start2`、`end2`），完整保留报告相似度 `identity_pct`、相对倒位方向（`strand2`），以及存放在 `attr(links, "ggchord_import")$sequences` 中的精确参考长度（`BVI_023A` `19,600 bp` 与 `Cflag_017A` `21,485 bp`）。

{{step:practice-paf-multiview:inputs}}

## 同源输入点阵图、共线性带与覆盖度 {#panels}

左图在 `coord_dotplot()` 上以 `geom_dotplot_segment()` 绘制全部 `11` 个 PAF 比对块，一眼可见中央大倒位（向下对角线）与四角末端反向重复。右图将同一份 `links` 表投影到 `coord_collinear()` 的 `geom_link_ribbon()`，并在外侧以 `500-bp` `stat_coverage()` 轨带（`empty_domain = "drop"`）分别呈现 `BVI_023A`（上方）与 `Cflag_017A`（下方）的覆盖度。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（原样使用 `inst/extdata/tutorial/emales-pair.paf`，`gggenomes` MIT）。
- **坐标域**：一基闭区间 `bp`，由 `read_paf()` 从零基半开 PAF 自动规范转换。
- **相关指南**：[序列点阵图](dotplot.md)、[共线性图](collinear.md)与 [Fusion 多视图组合](fusion.md)。

## 完整代码与成图 {#complete}

{{example:practice-paf-multiview}}
