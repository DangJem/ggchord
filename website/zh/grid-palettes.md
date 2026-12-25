色彩是扫视高密度比对最快的视觉通道——人眼甚至不用逐字拼读，隔着半个房间就能先一步锁定疏水核心、酸性斑块、嘌呤转换或碱基配对变化。**`scale_fill_residue()`**、**`scale_colour_residue()`** 与 **`pal_residue()`** 为核酸和蛋白质内置了多套经过科学校验的经典配色方案。

## 对比 DNA/RNA 三套内置配色方案 {#dna-palettes}

经直接核对 `R/scale-residue.R`，核酸内置方案涵盖 `"default"`、**`"nucleotide"`**（绿 `A`、蓝 `C`、黄 `G`、红 `T`）、**`"base_pairing"`**（突出 `A–T` 对 `G–C` 的配对强弱）以及 **`"purine_pyrimidine"`**（将嘌呤 `A/G` 与嘧啶 `C/T` 归组，一眼分辨转换与颠换！）。在下方同一段 DNA 上直观对比三者（留意模糊碱基 `N` 自动落入灰蓝 `#B8C1C5`，空位保持干净白底）：

{{example:grid-dna-palettes}}

研究富 GC 启动子或双链热稳定性时优先用 `"base_pairing"`；分析突变偏好性时优先用 `"purine_pyrimidine"`（同色即为转换，变色即为颠换！）。

## 直观对比蛋白质三套经典生化配色方案 {#aa-palettes}

蛋白质字母表（`alphabet = "AA"`）内置了 `"default"`、**`"chemistry"`**、**`"chemistry2"`**、**`"clustalx_static"`** 与 **`"taylor"`**。下面并排展示全部 `19` 种标准残基的三套代表方案——请特别留意**深色字母与底色之间的明度反差**：

{{example:grid-aa-palettes}}

从 `grid-aa-palettes.png` 实渲图中立刻能看出一项极有价值的配色洞见：**`"chemistry"`** 将疏水氨基酸（`P, A, V, I, L, M, F, W`）涂成极深炭灰（`#221E22`），放在深色黑字下面对比度偏弱——因此 `"chemistry"` 最适合搭配白底彩色字母（如 **`geom_logo()`** 或 **`representation = "text"`**）；而 **`"clustalx_static"`** 与 **`"taylor"`** 的明快色块，在常规 `"tile_text"` 方格矩阵上可读性远胜一筹！

## 通过 `values = ...` 传入克制的自定义科研配色 {#custom-palettes}

不同期刊的美学风格各异：有时饱和度很高的 `"taylor"` 色块放在柔和的通路图旁会显得过于刺眼。只需把一个**命名十六进制颜色向量**传给 `scale_fill_residue("AA", values = my_pal)`（旗舰图 `case-grid.R` 正是借此打造了温润优雅的低饱和生化配色！），深色字符立刻清晰悦目。

## 用 `geom_residue_tile()` 与 `geom_residue_text()` 精细拆控图层 {#split-layers}

`geom_grid()` 是把背景色块与居中字母打包好的便捷图层。当你希望分别控制两者样式——例如把背景方块调淡到 `alpha = 0.45` 同时保持前景字母浓黑锐利（`alpha = 1.0`），或者在底色块与字母之间巧妙夹入一条半透明高亮带——只需按先后顺序分别添加 **`geom_residue_tile()`** 与 **`geom_residue_text()`**！

## 用 `pal_residue()` 在代码其他位置复用同一套配色 {#pal-helper}

如果伴随的箱线图、汇总表或网页报告也需要严格复用完全相同的 `"clustalx_static"` 色值，直接调用 `pal_residue(alphabet = "AA", palette = "clustalx_static")` 即可取出权威命名向量，保证全篇论文图文配色毫厘不差。

## 核验核酸与蛋白配色的色盲友好度 {#cb-grid}

经典的 `"nucleotide"` 把绿色 `A` 与红色 `T` 并列，在红绿色觉障碍者眼中色相接近——但好在 `representation = "tile_text"` 在每格中央都印有清晰字母，信息并不*完全*依赖颜色！若画的是 `> 100` 列、不含文字的纯色条带（`"tile"`），建议通过 `values = ...` 换用蓝橙系色盲友好调色盘，兼顾彩色与黑白印刷。

## `scale_fill_residue()` 与 `scale_colour_residue()` 常见排查 {#pal-troubleshoot}

- **疏水暗色块上的黑字难以辨认：** 在 `representation = "tile_text"` 模式下将 `palette = "chemistry"` 改为 `"clustalx_static"` 或自定义柔和浅色调 `values = ...`。
- **全部残基都变成灰色（`#B8C1C5`）：** 核对 `alphabet = "DNA"` 是否匹配 `"AA"`，并确保字符大写。
- **冗余图例挤占宝贵宽度：** 格内已印有明确字符时，在 `scale_fill_residue()` 中传入 `guide = "none"`。
- **切换到 `representation = "text"` 模式后配色失效：** `"text"` 模式请改用 `scale_colour_residue()` 而非 `scale_fill_residue()`。

## 为自定义配色向量保留清晰图例或脚注说明 {#doc-custom-pal}

只要采用了自定义柔和色板，或改用了非默认的 `"purine_pyrimidine"`、`"base_pairing"` 而非 `"nucleotide"`，都应在图注里用半句话点明化学分组规则（例如“按嘌呤 A/G 与嘧啶 C/T 着色”），让初次读图的读者瞬间领会颜色背后的生物学含义。

## 合理设定 `na.value` 区分简并符号与终止密码子 {#na-value-tips}

`scale_fill_residue()` 默认使用柔和灰蓝 `na.value = "#B8C1C5"`，巧妙地把简并未知符（`N`、`X`、`B`、`Z`）与真实标准残基（鲜明彩色）及进化空位（`-`，纯白底）三者清晰区分开。切忌设 `na.value = "white"`，否则未测序的 `N` 缺口会被误看作真实缺失！

## 用半透明 `geom_residue_tile()` 衬托前景 `geom_feature()` 框 {#alpha-tiles}

在一张同时挂着三个基序框与酶切标记的 `40` 列密集比对图上，先用 `geom_residue_tile(alpha = 0.55)` 略微放轻底色，再叠上 `geom_residue_text()`，既能让前景注释线利落凸显，又保留了底层清晰的生化分组底韵。

## 让配色方案服务于具体科学问题而非随手默认 {#pal-question}

不要仅仅因为“看着好看”就随手选色！教学入门读 `A/C/G/T` 序列用 **`"nucleotide"`**；比较富 GC 基序、CpG 岛或热稳定性用 **`"base_pairing"`**；分析近缘病毒的转换与颠换突变偏好用 **`"purine_pyrimidine"`**；扫描蛋白质疏水核心、酸性裂缝与正电结合口袋则用 **`"clustalx_static"`** 或 **`"taylor"`**。

## 为什么 `"chemistry"` 在 `geom_logo()` 上表现极佳却慎用于暗砖矩阵 {#chem-logo-tip}

回顾 `grid-aa-palettes.png` 实渲图，在 `"chemistry"` 色板里疏水残基（`P, A, V, I, L, M, F, W`）是极深炭灰底色，压在黑字底下确实偏暗；但一旦把背景换成纯白（例如 **`geom_logo()`** 或 **`geom_grid(representation = "text")`**），这些深炭灰疏水字母反而变成了**极其锐利的印刷黑墨**！把 `"clustalx_static"` 留给彩砖、把 `"chemistry"` 留给白底标识，正是扬长避短的搭配。

## 打造低饱和柔和色板提升期刊主图质感 {#pastel-pal}

在一张包含代谢通路图、统计柱图与 `60` 列比对矩阵的多面板主图里，过高饱和度的原色会让比对矩阵抢走全部视觉焦点。像旗舰图 `case-grid.R` 那样把各生化分组的饱和度略微调柔、同时保留足够明度衬托深炭灰 `#1F2428` 文字，整版论文主图立刻变得优雅克制且极适合印刷。

## 用 `scale_for()` 隔离 `scale_fill_residue()` 与轨带填充色 {#grid-fill-iso}

因为 `geom_grid()` 把 `fill` 映射到残基类别，而顶部的 `geom_track_col()` 保守柱也常把 `fill` 映射到连续 `%` 保守度（参考 `grid-stats-bars.R`），直接挂一个全局 `scale_fill_signal()` 会瞬间冲毁残基配色！务必把定量轨带的填充标度包进 **`scale_for(scale_fill_signal(...), tracks = "cons")`**，让离散生化色与连续热图色井水不犯河水。

## 拆分 `geom_residue_tile()` 与 `geom_residue_text()` 实现局部强调 {#custom-emphasis}

把 `geom_grid()` 拆成显式的 `geom_residue_tile()` 与 `geom_residue_text()` 后，你能拥有像素级的视觉控制权：让催化活性列保持饱满实色（`alpha = 1`），把两侧可变区淡化至 `alpha = 0.28`，甚至把高亮框精确夹在底砖与文字*之间*，避免粗边框压住字母笔画。

## 用黑白灰度视角复核纯色条带与字符对比 {#grayscale-grid}

即便期刊网页版支持绚丽全彩，仍有许多读者习惯打印黑白稿件阅读。在 `"tile_text"` 模式下，清晰的深色字母天然充当了安全保底；而在没有文字的纯色条带（`"tile"`）鸟瞰图里，务必检查 `purine_pyrimidine` 或自定义 `values` 各组颜色在明度上是否拉开层次，避免仅靠亮度相同的红绿对比。

## 用 `pal_residue()` 提前预览任意残基配色表 {#preview-pal}

想提前看看 `"taylor"` 和 `"clustalx_static"` 哪一套更衬你的论文主图，完全不必每次重渲整张 `80` 列大图——用 `pal_residue(alphabet = "AA", palette = "taylor")` 一秒钟就能取出原始色值表做核对，并顺便与相邻通路图检查整体色彩协调度。

## 在无文字 `"tile"` 条带图上保留 `guide = "legend"` {#tile-legend-when}

在格内印有清晰字母的 `"tile_text"` 模式下，加 `guide = "none"` 最清爽省地；可一旦切换为不含文字的 `representation = "tile"` 纯色条带图，请务必恢复 **`guide = "legend"`**，因为此时颜色是传达碱基或生化分组的唯一视觉线索！

## 保持单元格边框克制轻盈（`grey35` 或更细） {#cell-border-ink}

过粗过黑的方格边框会在窄小单元格里与字母本身激烈争抢注意力。`ggchord` 默认采用克制的柔和细线框定列界，既保持行列齐整，又让生化底色与残基轮廓稳稳占据视觉主导。

## 为自定义 `values` 色板保持清晰图例顺序 {#custom-key-order}

在需要保留图例而非设为 `guide = "none"` 时，按“带电 → 极性 → 中性 → 疏水”的直观化学顺序排列色板分组，读者对照阅读会顺畅得多。

## 在灰度校样中复核色板亮度阶梯 {#pal-gray-proof}

打印一份黑白灰度草稿即可立刻看清：相邻的两类生化分组是否会坍缩成完全相同的灰色，提前规避印刷辨识难题。
