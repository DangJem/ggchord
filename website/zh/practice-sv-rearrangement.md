如何将全基因组结构变异总览（按共线区块、倒位易位、易位与末端重复着色，并叠加可移动元件与断点刻度）同局部基因断点放大面板（呈现单个基因箭头方向翻转）无缝衔接？本 **R1** 实战案例基于三个真实内源病毒组装（`BVI_069`、`BVI_008A` 与 `E4-10_112`，`gggenomes` MIT；Hackl et al. 2021），演示 `ggchord_fusion()` 与 `fusion_magnify_manual()` 的多尺度结构变异工作流。

{{figure:practice-sv-rearrangement}}

## 结构重排分类与断点位点 {#inputs}

将 `E4-10_112` 以反向展示（`orientation = c("E4-10_112" = -1)`）后，三个 `26.8 kb` 组装的病毒核心区恢复共线排列，同时清晰暴露两段可移动 `6 kb` Ngaro 逆转座子插入（`BVI_069` `7.9`-`14.3 kb` 与 `BVI_008A` `11.0`-`17.1 kb`）——其中 `BVI_008A` 的 Ngaro 元件以倒位易位形式跨越至 `E4-10_112`（`2.9`-`8.9 kb`），两侧由四个精确比对断点界定。

{{step:practice-sv-rearrangement:inputs}}

## 从全基因组总览到基因断点的多尺度融合放大 {#plot}

面板 A 结合 `geom_seq_region()` 高亮 Ngaro 插入区、`geom_link_ribbon()` 按显式结构变异事件着色（`Syntenic block`、`Inverted translocation (Ngaro)`、`Translocated block`、`Terminal repeat (TIR)`）与 `geom_site(shape = "tick")` 断点刻度；面板 B 通过 `layout_sequences(windows = ...)` 放大 `BVI_008A`（`7.5`-`22.5 kb`）与 `E4-10_112`（`2.5`-`19.5 kb`）的 `ATPase`、`MCP`、`MV12` 与 `pri-hel` 基因箭头，并由 `fusion_magnify_manual()` 将两幅面板连为一体、统一收集底部图例。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（原始成对比对、基因注释与 Ngaro 逆转座子区间均源自 `gggenomes` `emale` MIT 数据集；Hackl et al. 2021 *eLife* 10:e62622）。
- **坐标域**：1-based 闭区间基因组坐标（`domain_type = "cell"`，`26.8 kb` 病毒全长及 `15`-`17 kb` 窗口放大）。
- **相关指南**：[六个内源病毒基因组微共线性](practice-virophage-microsynteny.md)、[融合多面板布局](fusion.md)与[共线布局](collinear.md)。

## 完整代码与成图 {#complete}

{{example:practice-sv-rearrangement}}
