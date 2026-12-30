如何绘制紧凑的环形细胞器基因组图谱，同时保真重链（`+`）与轻链（`-`）基因排布、密集转运 RNA 以及跨起点控制区（`D-loop`），且不破坏环形坐标拓扑？本 **R1** 实战案例绘制官方人线粒体修订剑桥参考序列（**rCRS**，`NC_012920.1`，`16,569 bp`，NCBI RefSeq 公有领域）。

{{figure:practice-human-mtdna}}

## NCBI RefSeq 源坐标与跨起点 D-loop {#inputs}

随包表 `inst/extdata/practice/human_rcrs_mtdna.tsv` 直接解析自 NCBI RefSeq `NC_012920.1` 特征表，在一基闭区间 `bp` 下完整保留全部 `37` 个人线粒体经典基因（`13` 个蛋白编码 CDS、`2` 个 rRNA、`22` 个 tRNA）以及跨起点 `D-loop` 的两段边界（`16,024–16,569 bp` 与 `1–576 bp`）。

{{step:practice-human-mtdna:inputs}}

## 分链呼吸链复合物箭头与 tRNA 环 {#plot}

在 `coord_circular(start_angle = 0, direction = "clockwise", fit = "labels")` 上，`geom_seq_region()` 在 12 点钟方向以金色标出跨起点 `D-loop`，`geom_gene()` 配合 `position_lanes_strand()` 将重链（`+`）基因置于外侧、轻链（`-`，`ND6`）置于内侧并按呼吸链复合物着色，`geom_feature()` 沿骨架绘制全部 `22` 个 `tRNA` 区块。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（NCBI RefSeq `NC_012920.1` 原始特征坐标，美国政府公有领域；Andrews et al., *Nature Genetics* 1999）。
- **坐标域**：环形一基闭区间 `bp`（`1..16,569 bp`）。
- **相关指南**：[环形与多环图](circular.md)、[环形区间](circular-intervals.md)与[质粒图案例](plasmid-catalog.md)。

## 完整代码与成图 {#complete}

{{example:practice-human-mtdna}}
