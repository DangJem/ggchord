原始 BLAST 或 PAF 比对结果往往在主要共线区段之外混杂大量短小、低一致性的噪声命中。你可以保留全部记录并用透明度弱化弱匹配，也可以先用 **`filter_ggchord_links()`** 明确筛选阈值再绘图——并记录所选门槛，防止空白区域被误读为缺失数据。

## 按比对长度筛选并映射两个定量指标 {#after}

从跨度分别为 `21`、`6`、`12` 列的三条匹配出发，设定 `>= 10` 列的筛选门槛后会干净剔除 6 列短命中。在留下的两条 HSP（一致性分别为 `95%` 与 `75%`）上，用 `geom_dotplot_segment()` 同时映射 **`colour = identity_pct`** 与 **`linewidth = alignment_length`**，让序列相似度和匹配长度一目了然。

{{example:dotplot-length-filter}}

## 每行保留一条实际观测 HSP {#summaries}

合并或分箱后的通道可能跨越多个独立比对及其间的缺口。绘制 `geom_dotplot_segment()` 时，每条真实观测 HSP 保留一行升序整数起止坐标；绘制 `geom_dotplot_point()` 时，每行对应一对实际观测的查询位置与目标位置。`bundle_ggchord_links()` 与 `stat_link_bundle()` 适用于连带总览，切勿把汇总区间当作人工点阵斜线绘制。

> **数据与操作延伸阅读：** [证据操作与溯源](evidence-operations.md#validate)以及[读取比对与关系](import-relations.md)。

下一节：在[解读序列比对矩阵](dotplot-matrix.md)中扩展到多序列全对全矩阵。
