在平直的平行行上，清爽克制的标签排版能让读者一眼横向对比多条菌株的基因功能。`coord_collinear()` 与 `coord_chord()` 共享完全同一套标签图层与物理毫米排版策略——**`geom_seq_label()`**、**`geom_gene_label()`** / **`geom_feature_label()`**、**`label_layout_fixed()`** 与 **`label_layout_repel()`**——并提供了直观的水平锚点控制（`"start"`、`"center"`、`"end"`）。

## 将序列行名锚定在 `"start"`、`"center"` 或 `"end"` {#seq-anchors}

在 `geom_seq_label()` 中，**`anchor`** 决定每条序列编号落在展示行的左端（`"start"`）、正中（`"center"`）还是右端（`"end"`）：

{{example:collinear-seq-label-anchors}}

将 `hjust` 与 `offset_along` 和锚点边缘搭配使用，能让文字稳稳步出骨架之外而不碰擦刻度：

- **`anchor = "start"`** 配 `hjust = 1.1, offset_along = -2`：长短不一的序列编号沿左缘利落右对齐，完美避开刻度 `1`。
- **`anchor = "center"`** 配 `label_layout_fixed(side = "positive", offset = 4)`：序列名居中落在每条骨架正上方，适合注释稀疏的简洁面板。
- **`anchor = "end"`** 配 `hjust = -0.1, offset_along = 2`：让名称干净避开右侧末端箭头与全长刻度（`L`）。

## 只标注精选基因子集而不删减基因本体 {#subset-binding}

切勿为了减少文字拥挤而在传入 `geom_gene()` 前删掉假想蛋白——那样会抹掉真实的基因组上下文。请将**全部**记录保留在 `geom_gene(..., id = "genes")` 中，赋予唯一 **`feature_id`**，再仅把 `key_labels` 传给 **`geom_gene_label(..., layer = "genes")`**。

{{example:collinear-label-subset}}

仔细核对两行：所有 `"hypothetical"` 基因箭头都完好保留在各自链向轨道上，而外围标签只清晰标出 `recA`、`parA` 与 `dnaN`，并通过 `feature_id` 一一精准对应本体箭头。

## 用 `label_layout_repel(leader = "elbow")` 消除固定偏移撞字 {#repel-elbow}

当五个邻近基因紧挨着挤在一段短操纵子（`10–58 bp`）上时，`label_layout_fixed()` 必然会让名字互相重叠。切换为 **`label_layout_repel()`** 即可启用物理毫米避让求解器，用利落的直角肘形引线梳理标签：

- **`leader = "elbow"`**：从基因箭头引出干净的直角折线连向文本框。
- **`arrangement = "local"`**：将标签锁在各自锚点附近，避免漂移到行尾远端。
- **`fit = "wrap"`**、**`wrap = 14`** 与 **`max_lines = 2`**：将较长产物名折为紧凑窄列。
- **`padding = 1.6`**：确保相邻文字框之间保持清晰的毫米净距。

{{example:collinear-label-repel-elbow}}

## 在真实噬菌体线性行上自动切换跨骨架虚线 {#auto-linetype}

当外围标签的引线跨越彩色骨架或刻度轨时，实线容易暂时融进骨架笔画。开启 **`segment_linetype = "auto"`** 后，引线跨越自身骨架时会自动切换为虚线，离开后恢复实线。

下面将 `label_layout_repel(leader = "elbow")`、折行与 `segment_linetype = "auto"` 联合应用于 `MT108731.1` 与 `MT118296.1` 的真实编码序列：

{{example:collinear-label-auto-linetype}}

## `label_layout_fixed()` 与 `label_layout_repel()` 核心参数速查 {#label-reference}

| 参数 | `label_layout_fixed()` | `label_layout_repel()` | 实际含义 |
| --- | --- | --- | --- |
| `offset` | 物理 `mm` | 起始 `mm` | 骨架或基因轨上下的垂直离距 |
| `offset_along` | 物理 `mm` | — | 沿水平行向 `start` 或 `end` 外侧平移的微调距离 |
| `side` | `"positive"`、`"negative"`、`"auto"` | `"positive"`、`"negative"`、`"auto"` | 将文字放在水平标尺上方或下方 |
| `arrangement` | — | `"local"`、`"radial"`、`"perimeter"` | 控制标签贴近各自母箭头排布 |
| `leader` | `"none"`（默认）、`"straight"` | `"straight"`、`"elbow"`、`"none"` | 控制箭头到文字框之间的连接引线 |
| `segment_linetype` | 实线或自定义 | `"auto"`、实线、虚线 | 跨越自身骨架时自动转为虚线 |
| `fit`、`wrap`、`max_lines` | — | `"wrap"`、行宽字符数、最大行数 | 将冗长蛋白描述折入窄列文本框 |
| `padding` | — | 物理 `mm` | 相邻文字框之间的最小毫米留白 |

## 标签绑定、拥挤与导出尺寸不一致排查 {#label-troubleshooting}

多行共线性图中的标签问题几乎都集中在以下四类，每一类都有明确直接的解法：

- **重复或缺失 `feature_id`：** `geom_gene_label(..., layer = "genes")` 要求每一行标签唯一绑定到一支解算后的基因箭头。务必使用稳定坐标（如 `paste(seq_id, start, end, sep = "_")`）或 GFF3 基因座编号构造 `feature_id`——绝不要用 `"hypothetical protein"` 这类在真实基因组里高频重复的描述文本当主键。
- **找不到目标图层 `layer`：** 确认父 `geom_gene()` 图层确实设置了匹配的 `id = "genes"`。重名或拼错的 `id` 会立刻报错，绝不会静默猜测挂接对象。
- **预览窗看着舒展、导出期刊 PDF 却撞字：** `label_layout_repel()` 按当前图形设备的物理毫米测量文字框。将 `240 × 150 mm` 的宽大预览缩到 `160 × 100 mm` PDF 后，可用空间会大幅收紧。定稿前请务必用 `view_ggchord(width = 160, height = 100, units = "mm")` 检查，并以完全相同的尺寸调用 `ggsave()`。
- **超长单行蛋白名把整幅图一侧拉宽：** 在 `label_layout_repel()` 中启用 `fit = "wrap"`、`wrap = 14`–`18` 与 `max_lines = 2`，或将紧邻的成对基因拆分至骨架上下异侧（`side = "positive"` 与 `side = "negative"`）。

## 在同一行统筹行名、极性端标、基因标签与定量轨带 {#label-coexistence}

当同一条水平行同时挂载**四类**文字/图形元素——序列编号（`geom_seq_label()`）、末端极性（`5'`/`3'`）、基因标签（`geom_gene_label()`）与定量轨带（`layout_track()`）——为它们划清互不侵犯的空间分区最省心：

- **序列编号**固定在最左侧留白：`anchor = "start"`、`hjust = 1.15`、`offset_along = -4`（同时存在 `5'` 端标时推至 `-7`）。
- **骨架上方（`side = "positive"`）** 留给刻度标尺与定量轨带（`gap = 4.5`、`thickness = 8–10`）。
- **避让基因标签**要么越过定量轨带再向上伸展（`offset = 16`），要么干脆放到负链基因下方（`side = "negative"`、`offset = 8`），确保每个文本框稳稳落在干净空白上。

## 线性共线性标签排版的四个习惯 {#label-habits}

1. **在密集行上交替使用 `side = "positive"` 与 `side = "negative"`：** 如同四基因组共线性图旗舰案例那样，将相邻标签一上一下交替排布，在启动避让算法之前就先把可用横向空间翻了一倍。
2. **让行间距 `gap` 匹配标签高度：** 如果相邻行上方挂着约 `~12–16 mm` 高的避让标签且行间还要走连带，建议将 `layout_sequences(gap = 26)` 放宽，避免下排标签戳进上排行骨。
3. **避让 `annotation_seq_end_label()` 极性标注：** 若行端同时标了 `5'`/`3'`，将 `geom_seq_label(anchor = "start")` 再略微外移（如 `offset_along = -6`），确保序列名与 `5'` 互不碰擦。
4. **在最终导出尺寸下目视复核：** 避让文字框按当前设备的物理毫米测量。定稿前务必用 `view_ggchord(width = ..., height = ..., units = "mm")` 按目标栏宽预览，再执行 `ggsave()`。

## 对比 `arrangement` 模式与长文本折行策略 {#label-fit-modes}

在线性共线性图中，`label_layout_repel()` 的 **`arrangement = "local"`** 是最贴合直觉的默认选项：它让每个标注框紧贴各自母箭头正上方或正下方，读者视线沿着垂直方向即可瞬间把功能名与对应 CDS 配对，而不会让标签漂移到行尾远端。面对 `"major capsid protein"`、`"tail assembly protein"` 这类较长英文产物描述，搭配 **`fit = "wrap"`**（`wrap = 14`–`18` 与 `max_lines = 2`）即可折成规整紧凑的小文本框。

同时需留意字号与期刊栏宽的匹配关系：在 `180 mm` 双栏宽幅图中，`size = 2.6–3.0`（`~7.5–8.5 pt`）印刷锐利，单行可舒展容纳 `8–12` 个核心 CDS 标签而不出现急促折线。当某一区段基因超过 `20+` 个时，切忌为了全标而把字号硬压到 `2.2`（`~6 pt`）以下——更专业清晰的办法是保留全部编码箭头，仅通过 `geom_gene_label(data = key_genes, layer = "genes")` 精选标注最具诊断价值的基因，把其余假想蛋白或次要注释留在补充表格中。

### 处理重复显示窗口上的同名基因标注

只要同一条参考序列在同一张线性图中出现两份展示副本（存在 `instance_id`），请务必在父 `geom_gene()` 图层与子 `geom_gene_label()` 图层中同时映射 **`instance_id`** 与 `feature_id`。这一复合主键能保证每份副本各自独立绑定锚点，绝不会把 `A_copy1` 的引线错挂到 `A_copy2` 的对应箭头上。

### 让标签样式与 `theme_ggchord_publication()` 协调统一

出版级共线性图中，序列编号（`geom_seq_label()`）建议适当加粗并略大于基因标签（例如 `size = 3.2–3.5`、`fontface = "bold"`），基因名保持常规字重（`size = 2.6–2.9`），而引线采用纤细中性灰（`colour = "grey45"`），使读者第一眼锁定各行基因组身份、第二眼扫清核心基因分布、第三眼核对精确刻度数字，形成清晰的视觉阅读层级。

面对包含斜杠或连字符的超长蛋白描述（例如 `"5' to 3' DNA helicase-like protein"`）时，在目标导出尺寸下用 `view_ggchord()` 复核一次换行位置——若某一行末尾只孤零零掉出一个短词，将 `wrap` 微调 `±2` 个字符就能让文本框瞬间匀称美观。同时记住：若两个邻近基因组各自把长描述折成两行，务必预留充足的间距，让每一条肘形折线都能干脆利落地指向自己的母箭头，绝不发生引线交叉缠绕。克制每行展示的标签数量往往比堆满文字更有说服力——八个清晰舒展的核心基因名称，阅读价值远胜二十个挤作一团的模糊标签框。即使只展示精选子集文字，也请始终把完整的编码箭头保留在轨道上，避免篡改基因分布真实面貌。
