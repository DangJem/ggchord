如何将转录因子结合位点频率矩阵与其精确反向互补谱进行对照，并把经典序列 Logo 字符堆叠与逐列定量信息量柱状轨结合起来？本 **R1** 实战案例基于开放数据库 `JASPAR`（CC-BY 4.0）绘制 `19-bp` 人源 CTCF 结合矩阵（`MA0139.1`）。

{{figure:practice-ctcf-motif}}

## 源矩阵与反向互补推导 {#inputs}

文件 `inst/extdata/practice/jaspar_MA0139.1_CTCF.jaspar` 保存了原始四行碱基计数矩阵（`19` 列上的 `A`、`C`、`G`、`T` 计数）。按列归一化后得到规范频率表（`frequency`）、以 bits 为单位的精确香农信息量（`2 + sum(p * log2(p))`），以及通过反转列号 `19..1` 并互换 `A <-> T`、`C <-> G` 构造的精确反向互补矩阵。

{{step:practice-ctcf-motif:inputs}}

## 正向与反向互补双面板 Logo {#panels}

每个面板组合 `geom_grid()`（共识碱基行）、`geom_logo(method = "bits")` 以及顶部的 `geom_track_col()` 逐列信息量柱状轨（`0–2 bits`）。`ggchord_fusion()` 将正向（`5'->3'`）与反向互补（`3'->5'`）面板纵向堆叠并汇聚共享信息量色条。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（`JASPAR` `MA0139.1` 原始 PFM，CC-BY 4.0；均匀 0.25 DNA 背景、无小样本校正）。
- **坐标域**：一基 Motif 列号 `1..19`。
- **相关指南**：[序列网格图](grid-guide.md)、[网格 Logo 与统计](grid-logo-stats.md)与 [Fusion 多视图组合](fusion.md)。

## 完整代码与成图 {#complete}

{{example:practice-ctcf-motif}}
