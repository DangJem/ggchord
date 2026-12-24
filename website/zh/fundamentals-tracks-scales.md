当一幅图中同时出现基因、同源连带和定量信号（GC%、覆盖度、保守性）时，立刻会遇到两个核心问题：如何沿着序列骨架挂载定量轨带，以及如何在不冲突的前提下为不同图层分配**各自独立的填充标度**。本节一并讲清这两个机制，并介绍出版级出图必备的物理尺寸工作流。

## 用 `layout_track()` 挂载定量轨带 {#tracks}

轨带（track）是一条沿各参考序列（或指定 `rings` / `rows`）平行展开的独立物理带（单位为毫米）。先用 **`layout_track("gc", side = "positive", thickness = 10, gap = 2)`** 声明槽位，再向其中填入指定 `track = "gc"` 的任意 `geom_track_*()` 图层：

- `geom_track_area()` / `geom_track_line()` / `geom_track_point()` / `geom_track_step()`：绘制沿 `pos` 变化的连续信号
- `geom_track_col()` / `geom_track_bar()`：绘制分箱计数或覆盖比例柱图
- `geom_track_tile()` / `geom_track_interval()`：绘制分段色带或热图条带
- `stat_coverage(binwidth = ...)`：直接从特征区间表计算分箱覆盖比例或 `after_stat(mean_depth)`

这里有一条很实用的科学护栏：面积图与柱形轨带默认从 `baseline = 0` 起绘。如果你设定的 Y 轴范围不包含基线（例如默认 `baseline = 0` 却设置 `limits = c(30, 70)`），`ggchord` 会主动报错，提醒你在 `limits` 中包含 `0` 或显式设置 `baseline = 50`，防止截断基线导致视觉误导。

## 用 `scale_for()` 解决多图层标度冲突 {#scale-for}

在标准 ggplot2 中，所有图层共享唯一一个 `fill` 标度。但在基因组绘图中，我们经常要在同一张图里同时映射 `geom_gene(aes(fill = strand))`（离散型）与 `geom_link_ribbon(aes(fill = identity_pct))`（连续型）；若不划分作用域，就会触发共享填充类型冲突报错。

**`scale_for()`** 通过把标度限定到指定具名图层（`layers = "genes"`）或指定轨带（`tracks = "gc"`），优雅地解决了这一问题：

{{example:fundamentals-tracks-scales}}

观察上图中三个互不干扰的局部标度：`scale_fill_strand()` 只作用于 `"genes"` 图层，`scale_fill_identity_pct()` 只作用于 `"hits"` 连带，`scale_y_continuous("GC (%)", limits = c(0, 75))` 则专属于 `"gc"` 轨带的数值轴。

## 按真实物理尺寸预览、诊断与保存 {#export}

由于分道厚度（`thickness`）、间距（`row_gap`、`offset`）和标签避让框（`label_repel()`）均按**真实毫米尺寸**计算，随意拖拽 RStudio 绘图窗格并不能代表最终出版尺寸下的排布效果。正式出图建议遵循三步闭环：

1. **按目标印刷尺寸预览：** `preview <- view_ggchord(p, width = 180, height = 110, units = "mm")` 按精确画布渲染，并在 `preview$measurement` 中返回实测边界余量。
2. **导出前检查排布问题：** `diagnose_ggchord(p, width = 180, height = 110, units = "mm")` 在导出前主动报告被丢弃、重叠或裁切的标签。
3. **以一致尺寸保存文件：** `ggsave("figure.pdf", plot = p, width = 180, height = 110, units = "mm")`（导出 PNG 或 SVG 时保持完全相同的 `width`、`height` 与 `units`）。

> **数据与操作延伸阅读：** 参见[定量轨带](tracks.md)、[局部标度作用域](scale-scope.md)、[物理尺寸与导出](output.md)以及[诊断与性能](diagnostics.md)。

下一节：在[连接位置与区间](multi-sequence-links.md)中区分区间连带与点连接，随后在[比较四种坐标](multi-sequence-views.md)中横向对比四种多序列投影。
