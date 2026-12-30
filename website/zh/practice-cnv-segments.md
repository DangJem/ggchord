如何在对齐的染色体上同时叠加窗口级 log2 拷贝比散点、分段拷贝数水平线、二倍体参考包络带、数值坐标文本标注以及 B 等位基因频率（BAF）杂合性缺失区块？本 **R3** 设计示例参考 `CNVkit` 与 `CNVpytor` 风格，集中展示 ggchord 的定量轨图元（`geom_track_ribbon()`、`geom_track_segment()`、`geom_track_rect()`、`geom_track_point()` 与 `geom_track_text()`）。

{{figure:practice-cnv-segments}}

## 受控模拟 CNV 与 BAF 输入 {#inputs}

为清晰演示多层定量轨语法且不将模拟数据伪装为真实患者临床结果，脚本固定随机种子（`set.seed(2026)`），在三条染色体（`Chr1`、`Chr7`、`Chr17`）上生成 1 Mb 分箱数据并设置三处明确事件：`Chr1` 单拷贝扩增（`+0.56`）、`Chr7` 局部高倍扩增（`+1.18`）以及 `Chr17` 半合子缺失（`-0.94`，伴随杂合 BAF 分裂）。

{{step:practice-cnv-segments:inputs}}

## 在两条轨带上组合五种定量图元 {#tracks}

上方轨带（`cn`，`side = "positive"`）依次叠加 `±0.25` 二倍体 `geom_track_ribbon()` 包络、虚线零基线与粗黑分段水平线 `geom_track_segment()`、分箱散点 `geom_track_point()` 以及直接定位在 `(pos, y)` 的 `geom_track_text()` 事件标注。下方轨带（`baf`，`side = "negative"`）则将 `geom_track_rect()` 杂合性缺失高亮区块与分箱 BAF 散点配对。

## 复现声明 {#reproduction}

- **复现等级**：`R3`（固定 `set.seed(2026)` 的受控模拟教学数据集，借鉴 `CNVkit` 散点+分段线与 `CNVpytor` CN/BAF 工作流；非真实临床患者数据）。
- **坐标域**：一基闭区间 `bp` 染色体坐标与 1 Mb 窗口。
- **相关指南**：[定量轨带](tracks.md)、[共线性轨带](collinear-tracks.md)与[标度作用域](scale-scope.md)。

## 完整代码与成图 {#complete}

{{example:practice-cnv-segments}}
