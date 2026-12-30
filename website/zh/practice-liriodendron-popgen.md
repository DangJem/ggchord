如何在独立的定量标度上，同时展示一棵木本植物全部十九条染色体的全基因组遗传分化（$F_{\mathrm{ST}}$）与双群体核苷酸多样性（$\pi$）？本 **R1** 实战案例复现源自 `RIdeogram`（Artistic-2.0）的鹅掌楸（*Liriodendron chinense*）华东（`CE`）与华西（`CW`）群体遗传景观，生物学出处为 Chen 等人（*Nature Plants* 2019，DOI `10.1038/s41477-018-0323-6`）。

{{figure:practice-liriodendron-popgen}}

## 源数据与窗口坐标 {#inputs}

输入文件 `inst/extdata/practice/liriodendron_karyotype.tsv.gz`、`liriodendron_fst_ce_cw.tsv.gz` 与 `liriodendron_pi_ce_cw.tsv.gz` 包含全部 `19` 条染色体（总长 `1.75 Gb`）及 `1,196` 个滑动窗口（宽 `2 Mb`、步长 `1 Mb`，一基闭区间 `bp`，零越界窗口）。每个窗口锚定在其一基整数中点 `pos = (Start + End) %/% 2L`，并将 `CE` 与 `CW` 两群体整理为长表，以便在同一轨带上叠加两条曲线。

{{step:practice-liriodendron-popgen:inputs}}

## 独立标度的同心定量轨 {#tracks}

通过 `layout_track(side = "positive")` 叠加两条外侧轨带：内侧青绿轨使用 `geom_track_area()` 绘制 $F_{\mathrm{ST}}$（`0` 至 `0.16`），外侧轨带使用 `geom_track_line()` 叠加华东（`#D95F02`）与华西（`#2B6CB0`）两群体的 $\pi$ 曲线（`0` 至 `0.0052`）。独立的 `scale_for(..., tracks = ...)` 调用分别管理两条轨带的纵轴范围与图例。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（`RIdeogram` v0.2.2 原始群体遗传滑窗表，Artistic-2.0；Chen et al., *Nature Plants* 2019）。
- **坐标域**：一基闭区间 `bp` 染色体长度与 `2 Mb` 滑动窗口。
- **相关指南**：[弦图轨带](chord-tracks.md)、[定量轨带](tracks.md)与[标度作用域](scale-scope.md)。

## 完整代码与成图 {#complete}

{{example:practice-liriodendron-popgen}}
