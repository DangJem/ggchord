`ggchord` 绝不会在绘图背后偷偷执行基序检索、引物比对、酶切消化或蛋白翻译。相反，它提供了一套显式、可核验的准备函数，让每一条生物学坐标、酶切边界与序列统计量在进入绘图图层之前都完全透明可查。

## 引物、酶切位点、常见特征与序列统计 {#search-and-stats}

六组核心辅助函数可直接将原始 DNA 或蛋白质序列表整理为标准 `ggchord` 数据框：

- **`primer_catalog()`** 与 **`find_primer_bindings()`** 将内建标准测序引物库（或自定义引物表）匹配到线性或环状分子上（`circular = TRUE`），记录退火碱基数、错配数与唯一性。
- **`find_restriction_sites()`** 与 **`filter_restriction_sites()`** 扫描 REBASE 限制性内切酶识别基序（保留精确的碱基间 `cut_top` / `cut_bottom` 边界与黏末端类型），并支持按单切点、6-bp 酶或商用酶筛选。
- **`find_common_features()`** 对照随包精选质粒特征数据库自动识别常见载体元件（`ori`、`AmpR`、启动子、终止子等）。
- **`sequence_statistics()`** 计算精确长度、GC% 与 AT%；**`build_ggchord_cds()`** 配合 **`translate_ggchord_cds()`** 组装编码区模型，并依据显式声明的 NCBI 遗传密码表（如大肠杆菌/质粒编码区采用 `genetic_code = 11L`）翻译为氨基酸序列。
- **`alignment_frequencies()`** 与 **`alignment_differences()`** 在任意比对对象上汇总逐列残基频数以及相对于参考行的替换差异。

{{example:biology-search-stats}}

## 将检索结果直接送入环状质粒图 {#plasmid-scan}

由于每项检索函数都直接输出规范的 `seq_id`、`start`/`end`（或 `pos`）、`strand` 与唯一身份列（`primer_id`、`site_id`），你可以将其结果无缝接入 **`geom_primer()` / `geom_primer_label()`**、**`geom_site()` / `geom_site_label()`** 以及 **`geom_cuts()` / `geom_cuts_label()`**，并在 **`layout_annotations(preset = "circular_inside")`** 下实现形状与文字的独立绑定与冲突检校。

{{example:biology-plasmid-scan}}

> **相关指南：** 在质粒绘图中实战应用见[引物位点与酶切边界](circular-cuts.md)，浏览 13 套质粒完整范例见[质粒图完整案例](plasmid-catalog.md)，蛋白质比对展示见[蛋白质比对、参考点差与序列标识模式](grid-proteins.md)。
