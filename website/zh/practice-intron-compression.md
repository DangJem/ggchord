如何可视化全长 `59.4 kb`、编码外显子仅宽 `60–150 bp` 却被 `10–25 kb` 长内含子分隔的真核基因——既不把骨架切碎成不连续片段，也不篡改真实基因组坐标？本 **R1** 实战案例基于 `ggtranscript`（MIT；Zhang et al., *Bioinformatics* 2022）的 Ensembl 人类 `PKNOX1` 六条转录本，通过 `layout_sequences(interval_scale = ...)` 对照展示真实基因组比例与分段内含子压缩比例。

{{figure:practice-intron-compression}}

## 推导共享内含子区间 {#inputs}

随包表格 `inst/extdata/practice/ggtranscript_pknox1_annotation.tsv`（`chr21:42,974,510–43,033,931` 上 `112` 行记录）全长 `59,422 bp`。合并六条展示转录本的全部外显子区间，即可得到任何转录本均无外显子重叠且宽度超过 `400 bp` 的纯内含子间隔。为这些共享内含子指定 `scale = 0.05` 可将其压缩 20 倍，同时令所有编码外显子、UTR、NMD 外显子与保留内含子保持完整的 `1.0x` 显示宽度。

{{step:practice-intron-compression:inputs}}

## 同步分段投影与真实坐标轴 {#plot}

面板 A 呈现未压缩的线性坐标，长内含子占据超过 `85%` 的画布宽度。面板 B 在 `coord_collinear()` 中应用 `layout_sequences(interval_scale = shared_introns)` 并以浅琥珀色 `geom_seq_region()` 带标出压缩内含子区段。所有骨架、外显子、`CDS`、标签与 `scale_seq_continuous()` 兆碱基刻度均共享同一单调分段映射，确保读者始终读取到真实的基因组坐标。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（原始 `ggtranscript` v1.0.0 MIT `pknox1_annotation`；Zhang et al. 2022）。
- **坐标域**：一基闭区间基因组坐标（`domain_type = "cell"`，人类 `chr21` 上 `59,422 bp` 基因座）配合分段线性显示变换（共享内含子 `> 400 bp` 取 `scale = 0.05`）。
- **关联指南**：[直线共线性](collinear.md)、[人类 SOD1 多转录本结构与剪接连接](practice-transcript-isoforms.md) 与 [Fusion 组合布局](fusion.md)。

## 完整代码与图形 {#complete}

{{example:practice-intron-compression}}
