蛋白质多序列比对涵盖 20 种氨基酸，单列香农信息量上限高达 `log2(20)` ≈ 4.32 bits。`geom_grid()` 的参考点差模式与 `geom_logo()` 的多种高度标度，能让保守催化核心与关键点突变一目了然。

## 用参考点差模式突出残基替换 {#reference-diff}

当 90% 的位点都与参考序列一致时，给每个格子上色反而会制造视觉噪音。向 `geom_grid()` 传入 `reference = "Ref"` 后，参考行保持完整氨基酸字母，其余行中与参考一致的残基则替换为安静的圆点（`.`），只有真正的氨基酸替换和缺口（`-`）才着色显示。

`scale_fill_residue("AA", palette = ...)` 内置 `"default"`、`"chemistry"`、`"chemistry2"`、`"clustalx_static"` 与 `"taylor"` 等方案，也支持传入自定义十六进制色表。

{{example:grid-protein-diff}}

## 对照概率标度与香农比特标度序列标识 {#logo-methods}

`geom_logo()` 提供两种主要高度标度：

- **`method = "probability"`** 将每列统一拉满至高度 `0..1`，按残基频率直观展示比例，高变区的次要等位残基也清晰可辨；
- **`method = "bits"`** 按香农信息量缩放列高，高度保守的催化位点会显著高出高变区。

{{example:grid-logo-methods}}

> **数据与操作延伸阅读**：[字符位置与折行反查](residue-positions.md)、[主题与调色板](themes-palettes.md)、[序列检索、翻译与统计](sequence-biology.md)。
