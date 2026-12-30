如何在同一基因模型上将经典外显子包含剪接与可变外显子跳跃剪接分侧对比，并配套展示 RNA-seq 读段覆盖深度？本 **R3** 设计示例参考 `ggsashimi` 风格，展示双向同序列弧线（`geom_link_line()` 配合 `side = "positive"` / `"negative"` 与 `arc_scale = "sqrt"`）、`geom_feature()` 外显子模型与 `geom_track_area()` 覆盖轨。

{{figure:practice-splice-sashimi}}

## 外显子模型、覆盖度与双向剪接弧 {#inputs}

`Control` 与 `SRSF1_KD` 两种条件共享同一个五外显子 `12-kb` 位点（琥珀色 `Exon 3` 为盒式外显子）。相邻外显子的经典包含连接（`Exon 1–2`、`2–3`、`3–4`、`4–5`）路由于基因上方（`side = "positive"`），而 `Exon 2–4` 外显子跳跃连接路由于下方（`side = "negative"`），线宽直接映射支持的剪接读段数。

{{step:practice-splice-sashimi:inputs}}

## 用 `arc_scale = "sqrt"` 平衡不同跨度的弧高 {#plot}

设置 `arc_scale = "sqrt"` 可平滑压缩长跨度外显子跳跃弧与短相邻内含子弧之间的高度比（跨度扩大 `4×` 时弧高仅增至 `2×` 而非 `4×`），在紧凑的发表版面中同时兼顾长短剪接事件的可读性。

## 复现声明 {#reproduction}

- **复现等级**：`R3`（受控教学 RNA-seq 覆盖与剪接读段数数据集，演示可变盒式外显子跳跃，借鉴 `ggsashimi` Garrido-Martín et al. 2018）。
- **坐标域**：一基闭区间 `bp`（`1..12,000 bp`）。
- **相关指南**：[共线性图](collinear.md)、[共线性特征](collinear-features.md)与[共线性轨带](collinear-tracks.md)。

## 完整代码与成图 {#complete}

{{example:practice-splice-sashimi}}
