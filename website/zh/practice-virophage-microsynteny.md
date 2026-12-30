如何将全基因组核苷酸相似带、分链蛋白编码基因、末端反向重复（TIR）、整合型逆转座子以及逐基因组 GC 含量整合到同一幅微共线性图中？本 **R1** 实战案例复现 `gggenomes` v1.2.0（MIT）中的六个内源病毒基因组（`EMALE01`）研究，原载于 Hackl 等人（*eLife* 2021，DOI `10.7554/eLife.62622`）。

{{figure:practice-virophage-microsynteny}}

## 源数据与零基到一基坐标转换 {#inputs}

全部六份表（`gggenomes_emale_seqs.tsv.gz`、`genes`、`ava`、`tirs`、`ngaros` 与 `gc`）原样取自 `gggenomes`（MIT）。由于 50 bp GC 窗口文件（`gggenomes_emale_gc.tsv.gz`）采用零基半开区间 `[start, end)`，脚本显式将其转换为一基整数中点 `(start + 1L + end) %/% 2L`。成对全比对保留真实的 `map_match / map_length` 核苷酸相似度百分比与倒位方向。

{{step:practice-virophage-microsynteny:inputs}}

## 分层基因、移动元件、相似带与 GC 轨 {#layers}

在 `coord_collinear(axis = "x")` 上，`geom_link_ribbon()` 配合 `scale_fill_identity_pct()` 连接相邻基因组；金色 `geom_feature()` 区块标出整合的 Ngaro 逆转座子，黑色 `geom_feature()` 区块标出末端反向重复，分链 `geom_gene()` 箭头区分主要衣壳蛋白、包装 ATP 酶、整合酶、蛋白酶与复制相关基因。每条基因组上方的 `50-bp` `geom_track_line()` 清晰呈现 Ngaro 插入区的特征性 GC 偏移。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（`gggenomes` v1.2.0 MIT 原始数据集；Hackl et al., *eLife* 2021）。
- **坐标域**：一基闭区间 `bp`（对 GC 窗口显式执行零基半开转换）。
- **相关指南**：[共线性特征](collinear-features.md)、[共线性轨带](collinear-tracks.md)与[标度作用域](scale-scope.md)。

## 完整代码与成图 {#complete}

{{example:practice-virophage-microsynteny}}
