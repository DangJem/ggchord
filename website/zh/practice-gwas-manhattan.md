如何在紧凑的环形染色体图谱上同时比较多个性状的全基因组关联信号（`-log10(P)`），且不丢弃任何背景标记？本 **R1** 实战案例完整绘制 `rMVP` v1.4.6（Apache-2.0；Yin et al., *Genomics, Proteomics & Bioinformatics* 2021）随包 `pig60K` 三性状 GWAS 数据集中的全部 `44,579` 个常染色体与 X 染色体 SNP。

{{figure:practice-gwas-manhattan}}

## 源数据与 SNP 坐标 {#inputs}

文件 `inst/extdata/practice/rmvp_pig60k.rds` 包含完整的 `pig60K` 三性状汇总表（`44,580` 个位点）。因 `pig60K` 中 `Y` 染色体仅含单个标记，脚本显式予以剔除；`1`–`18` 号及 `X` 染色体保留观测到的最大标记位置（`max(Position)`，单位 `bp`）。所有位点均计算 `-log10(P)`，并将全基因组显著峰（`P < 5e-8`）单独拆分叠加为红色高亮，背景位点不做抽样或删除。

{{step:practice-gwas-manhattan:inputs}}

## 三层同心曼哈顿轨 {#tracks}

在 `coord_chord()` 外围通过 `layout_track(side = "positive")` 叠加三条同心轨（`t1`、`t2`、`t3`）。每个性状借助 `scale_for()` 独立持有各自的 `scale_y_continuous()` 与奇偶染色体交替配色，叠加的红色散点标出性状 `1`、`2` 与 `3` 中 `P < 5e-8` 的显著峰。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（`rMVP` v1.4.6 原始 `pig60K` Apache-2.0 汇总表；Yin et al. 2021）。
- **坐标域**：一基基因组 SNP `Position`（`bp`）；未对背景点下采样或修改 P 值。
- **相关指南**：[弦图轨带](chord-tracks.md)、[定量轨带](tracks.md)与[标度作用域](scale-scope.md)。

## 完整代码与成图 {#complete}

{{example:practice-gwas-manhattan}}
