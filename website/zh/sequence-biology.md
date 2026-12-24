`ggchord` 绘图时绝不会在后台悄悄检索基序、匹配引物、模拟酶切或翻译蛋白。它提供了一套显式、可核查的准备函数，将所有分析结果返回为普通 R 数据框，方便你在送入图层之前逐项复核。

## 引物、酶切位点、常见元件与序列统计 {#search-and-stats}

六组核心准备函数将原始 DNA 或蛋白序列直接整理为规范的 `ggchord` 表格：

- **`primer_catalog()`** 与 **`find_primer_bindings()`** 将标准测序引物（或自定义引物表）退火定位到线性或环状分子（`circular = TRUE`），记录精确区间、错配数与唯一性。
- **`find_restriction_sites()`** 与 **`filter_restriction_sites()`** 扫描 REBASE 酶切识别位点，输出精确的碱基间 `cut_top` / `cut_bottom` 边界，并可筛选单酶切或指定内切酶。
- **`find_common_features()`** 对照内置精选数据库识别常见质粒功能盒（`ori`、`AmpR`、启动子、终止子）。
- **`sequence_statistics()`** 计算序列长度、GC% 与 AT%；**`build_ggchord_cds()`** 配合 **`translate_ggchord_cds()`** 按显式 NCBI 遗传密码表（如细菌/质粒用 `genetic_code = 11L`）组装并翻译编码序列。
- **`alignment_frequencies()`** 与 **`alignment_differences()`** 汇总多序列比对中逐列残基频数以及相对参考行的差异位点。

{{example:biology-search-stats}}

## 将检索结果直接接入质粒圆图 {#plasmid-scan}

由于上述检索结果已自带规范的 `seq_id`、`start`/`end`（或 `pos`）、`strand` 与唯一编号（`primer_id`、`site_id`），可直接传给 `geom_primer()` / `geom_primer_label()` 和 `geom_site()` / `geom_site_label()`，配合 `layout_annotations(preset = "circular_inside")` 一步成图。

{{example:biology-plasmid-scan}}

> **相关章节**：[引物位点与酶切边界](circular-cuts.md)、[质粒图完整案例](plasmid-catalog.md)、[蛋白质比对、参考点差与序列标识模式](grid-proteins.md)。
