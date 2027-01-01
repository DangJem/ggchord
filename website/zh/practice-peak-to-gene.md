如何将上方表观信号轨带中的远端增强子峰直接连接到下方对应的靶基因启动子，并在高度不等的增强子峰之间绘制峰顶至峰顶的染色质接触拱，同时不依赖脆弱的手工像素偏移？本 **R2** 实战案例基于真实 GRCh38 人类 β-珠蛋白（`HBB`）位点控制区（`chr11:5.224-5.303 Mb`），结合 NCBI RefSeq 基因与 ENCODE Phase 3 cCRE 及 DNase-seq 数据，演示 `geom_link_line(layer = ..., layer2 = ..., anchor = ..., anchor2 = ...)` 的图层要素几何锚定能力。

{{figure:practice-peak-to-gene}}

## 真实 GRCh38 β-珠蛋白位点与 ENCODE 调控峰 {#inputs}

该 `79 kb` 基因组窗口（`chr11:5,224,001-5,303,000`）汇集了 `8` 个 RefSeq 人工校验基因（`HBB`、`HBD`、`HBBP1`、`BGLT3`、`HBG1`、`HBG2`、`HBE1`、`OR51B4`）、`30` 个 ENCODE Phase 3 SCREEN 候选顺式调控元件（`cCREs`，涵盖五个经典位点控制区高敏位点 `HS1`-`HS5`，`z_score = 5.95-7.80`）以及 `70` 个 ENCODE DNase-seq 高敏簇。

{{step:practice-peak-to-gene:inputs}}

## 图层要素几何锚定（`layer` / `layer2`） {#plot}

无需手工猜测会随轨带厚度、间距或基因分层变化而错位的固定偏移量，`geom_link_line()` 可直接绑定到目标图层的最终排版几何边界：

- **增强子至靶基因调控环**：设置 `layer = "ccre_stems", layer2 = "hbb_genes", anchor = "negative", anchor2 = "positive"`，每条带箭头曲线均从对应 ENCODE cCRE 峰柱底端精准出发，落至靶珠蛋白基因转录起始位点的上边界（通过 `aes(feature_id2 = feature_id2)` 消除指定源位置处的靶基因歧义；标识与位置矛盾时明确报错）。
- **LCR 内部峰-峰接触拱**：设置 `layer = "ccre_peaks", layer2 = "ccre_peaks", anchor = "positive"`，虚线拱直接从排布完成的 `HS1`-`HS5` 峰顶圆点起跳，并自动跨越高低不等的相邻峰顶。

## 复现声明 {#reproduction}

- **复现等级**：`R2`（真实 GRCh38 坐标与信号得分来自 NCBI RefSeq `ncbiRefSeqCurated`［公有领域］与 ENCODE Phase 3 `encodeCcreCombined` / `wgEncodeRegDnaseClustered`［CC-BY-4.0］，配合 Carter et al. 2002 与 Palstra et al. 2003 报道的经典 3C/Capture-C 活性染色质枢纽互作）。
- **坐标域**：1-based 闭区间基因组坐标（`domain_type = "cell"`，起自 GRCh38 `chr11:5,224,001` 的 `79,000 bp` 窗口）。
- **相关指南**：[共线定量轨带](collinear-tracks.md)、[转录本异构体与剪接连接](practice-transcript-isoforms.md)与[标度与图例](scale-scope.md)。

## 完整代码与成图 {#complete}

{{example:practice-peak-to-gene}}
