蛋白质多序列比对涵盖 20 种氨基酸，每列最高可携带 `log2(20)` ≈ 4.32 比特的香农信息量。两项内置功能让保守催化核心与单点替换一目了然：`geom_grid()` 的参考点差模式与 `geom_logo()` 的可选高度标度。

## 用参考点差模式凸显氨基酸替换 {#reference-diff}

当 90% 的残基都与焦点序列一致时，给每个格子上色反而制造视觉噪音。向 `geom_grid()` 传入 `reference = "Ref"` 后，参考行照常显示完整氨基酸序列，其余行与参考相同的位点自动淡化为安静的点号（`.`），只有真正的替换与缺口（`-`）才着色显示——配合 `ggchord(aln)` 只需六行代码即可成图。

`scale_fill_residue("AA", palette = ...)` 内置 `"default"`、`"chemistry"`、`"chemistry2"`、`"clustalx_static"` 与 `"taylor"` 等蛋白质调色板，也可以像 CHS 旗舰图那样传入自定义命名十六进制色表。

{{example:grid-protein-diff}}

## 比较概率高度与香农信息量（bits）序列标识 {#logo-methods}

`geom_logo()` 提供两种最常用的高度标度（另支持 `"count"`）：

- **`method = "probability"`** 将每列拉满至统一高度（`0..1`），即使在高度变异位点也能读出精确的残基组成比例。
- **`method = "bits"`** 按香农信息量缩放列高，让严格保守的催化位点在变异背景中一目了然地高高耸立。

{{example:grid-logo-methods}}

> **数据与操作延伸阅读：** [字符位置与比对](residue-positions.md)、[主题与调色板](themes-palettes.md)以及[序列检索、翻译与统计](sequence-biology.md)。

继续阅读 60 列真实植物蛋白质比对实战案例：[查尔酮合酶催化核心比对网格图旗舰案例](case-grid.md)。
