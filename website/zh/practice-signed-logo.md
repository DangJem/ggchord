如何绘制有符号生物物理结合能（`-ΔΔG`，单位 `kcal/mol`），让有利碱基在零基线上方堆叠、不利碱基在零基线下方堆叠，而无需将能量矩阵强行转换为概率单纯形？本 **R1** 实战案例借助 `geom_logo(method = "weight")` 复现 `Logomaker`（MIT；Kinney et al., *PNAS* 2010，`107(20):9158–9163`）经典的大肠杆菌（*Escherichia coli*）CRP 结合能序列 Logo。

{{figure:practice-signed-logo}}

## 源能量矩阵与有符号权重约定 {#inputs}

文件 `inst/extdata/practice/logomaker_crp_energy.txt` 保存了原始 `26` 位点大肠杆菌 CRP 结合能矩阵（`kcal/mol`）。对每项取负即得结合亲和力（`-ΔΔG`）：正权重表示稳定 CRP 结合的有利碱基并从零基线向上堆叠，负权重表示降低结合的替换并从零基线向下堆叠。

{{step:practice-signed-logo:inputs}}

## 有符号字符堆叠与逐列能量跨度 {#plot}

`geom_logo(aes(pos = column, letter = letter, weight = weight), data = crp_long, method = "weight", alphabet = "DNA")` 在覆盖所有已声明可见权重列的 `y = 0` 基线两侧分别堆叠正负字符，清晰展现 `TGTGA ... TCACA` 回文 CRP 半位点。配套的 `geom_track_col()` 汇总每个位点的总能量特异性跨度（`max - min`，`kcal/mol`）。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（`Logomaker` v0.8 MIT 原始 `crp_energy_matrix.txt`；Kinney et al., *PNAS* 2010）。
- **坐标域**：一基 Motif 列号 `1..26`（由零基 `pos` `0..25` 显式转换）。
- **相关指南**：[序列网格图](grid-guide.md)、[网格 Logo 与统计](grid-logo-stats.md)与[人 CTCF 结合 Motif Logo](practice-ctcf-motif.md)。

## 完整代码与成图 {#complete}

{{example:practice-signed-logo}}
