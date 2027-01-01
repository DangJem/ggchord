在镜像桑基图中，所有文字标签都应该停靠在左右两列的**外翼**，把中央走廊百分之百让给同源流带。由于左右两列分别朝向画布相反的边缘，熟练掌握 **`geom_seq_label()` 锚点**、**按列翻转的 `geom_gene_label()`（`side = "negative"` / `"positive"`）**、**折线引线**与**自动折行**，就能让 16 条以上的完整基因描述清晰锐利、既不闯入走廊也不撞出画框。

## 对比双列序列名的三种锚点：`"start"`、`"center"` 与 `"end"` {#anchors}

序列标题该停在竖直镜像标尺的哪个端头？并排对照 **`anchor = "start"`**、**`"center"`** 与 **`"end"`**：

{{example:sankey-seq-label-anchors}}

按骨架密度与注释布局选用合适锚点：

- **`anchor = "start"`（左图）：** 将 **Alpha** 与 **Beta** 干净地安放在每列 `pos = 1` 起点*上方*（`offset_along = -4 mm`）——当流带与基因箭头占满整根标尺中段时最利落（`case-sankey.R` 正是配以水平侧偏与 `vjust = 0` 使用该锚点）。
- **`anchor = "center"`（中图）：** 让名称停靠在标尺中段外侧（`side = "negative", offset = 5 mm`）。适合流带稀疏、走廊开阔的概览图，但须留出足够外偏距离以免碰上刻度或外挂轨带。
- **`anchor = "end"`（右图）：** 把名称落在 `pos = L` 箭头*下方*（`offset_along = 5 mm`）。适合上方紧挨大图标题或分面条带的情况——只需保证相邻序列 `gap` 足够宽（`>= 12 mm`），防止第 1 条底标蹭到第 2 条顶刻度！

留意 `R/coord-sankey.R` 内置的一处细节：在竖排 `axis = "y"` 桑基图上若未显式设置 `orientation = "horizontal"`，投影后的序列名默认顺着竖轴平行排布。凡遇到超过 `4–5` 个字符的真实登录号（如 `MT108731.1`），务必像 `sankey-intermediate` 和 `case-sankey.R` 那样显式指定 `label_layout = label_layout_fixed(orientation = "horizontal", ...)` 并配左列 `hjust = 1`、右列 `hjust = 0`，阅读才最为舒展！

## 用折线引线将精选关键基因向外排布 {#subset-elbow}

当基因组包含几十个 CDS 且其中一半只是 `"hypothetical"` 时，让 **`geom_gene(id = "genes")`** 完整保留**全部**基因上下文，再将标签表筛选为重点子集（`key_labels <- genes[genes$name != "hypothetical", ]`），通过稳定键 **`feature_id`** 将 **`left_labels`** 朝外向左推（`side = "negative", hjust = 1`）、**`right_labels`** 朝外向右推（`side = "positive", hjust = 0`）：

{{example:sankey-label-subset-elbow}}

仔细欣赏成图中体现的两项细腻设计：

1. **双翼对称且中央走廊彻底留空：** **`recA`**、**`dnaN`** 与 **`parA`** 利落水平排列在双列外侧，把中间全部空间干干净净留给同源流带！
2. **自动虚线引线诚实提示跨脊骨连接：** 留意左列的 **`recA`**、**`dnaN`** 与右列的 **`parA`**：由于它们位于骨架另一侧的基因上，`ggchord`（`segment_linetype = "auto"`）会**自动把跨过骨架的那段引线切为虚线**，让读者一眼看懂引线是绕过脊骨连向对侧箭头，而非误指近侧特征！

## 带自动折行的 `label_layout_repel()` 与手工精排 `label_layout_fixed()` 对比 {#repel-vs-fixed}

| 布局策略 | 最适用场景 | 核心参数 | 取舍 |
| --- | --- | --- | --- |
| `label_layout_repel(arrangement = "local", fit = "wrap", ...)` | 正式多基因桑基图（`10–30` 个 CDS，如 `case-sankey.R`） | `orientation = "horizontal"`、`wrap = 22`、`max_lines = 3`、`padding = 1` | 无需手工算坐标，自动适应画布宽度 |
| `label_layout_fixed(orientation = "horizontal", ...)` | 序列标题或少数精选标注 | `offset_along`、`side = "negative"` / `"positive"`、`offset` | 毫米级精确可复现 |

留意 `case-sankey.R` 中 `fit = "wrap", wrap = 22, max_lines = 3` 的巧思：与其把长酶名硬压成几乎看不见的 `2 pt` 小字，`label_layout_repel()` 会把它们自动折成工整的三行短块，并沿双翼整齐向外对齐（左侧 `hjust = 1`、右侧 `hjust = 0`）。

## 为何 `fit = "labels", clip = "off"` 在镜像双列中格外关键 {#symmetric-margins}

与只在右侧外伸标签的单列图不同，镜像桑基图同时向**左右相反两翼**（或 `axis = "x"` 下的**上下两端**）外伸文字。在末尾固定加上 **`coord_sankey(..., fit = "labels", clip = "off")`** 会启用 `ggchord_sankey_label_limits()`，为双侧分配**均衡对称的边距预算**，防止任意一侧文字溢出 PDF 边界或把另一侧挤压扁平。

## 桑基图标签定稿前四项检查 {#labels-checklist}

1. **左列外侧 = `side = "negative", hjust = 1`；右列外侧 = `side = "positive", hjust = 0`：** 每张 `axis = "y"` 图都记牢这对镜像口诀。
2. **在 `geom_gene_label()` 上给基因箭头加引线时首选 `anchor = "tail"`**（如 `case-sankey.R`），让所有引线整齐从箭头尾部出发而不扎进箭尖。
3. **核对 `layer = "genes"` 与 `id = "genes"` 一一匹配**，且两层都在 `aes()` 中映射了稳定 `feature_id` 键。
4. **混排 `anchor = "start"`/`"end"` 标题与密集外翼标签时留足 `layout_sequences(gap = 16–20)`**，避免上下相邻序列互相蹭边。

## 撞线、反转与裁切标签快速排查 {#labels-troubleshoot}

- **长基因名闯进了中央流带走廊：** 检查是否写反了 `side`（左列 `left:` 须 `"negative"`，右列 `right:` 须 `"positive"`）与 `hjust`（左 `1`、右 `0`），确保文字向走廊*外侧*展开。
- **左右边缘长登录号被裁断：** 在 `coord_sankey()` 中补上 `fit = "labels", clip = "off"`；若总宽超限，可适当减小 `column_gap` 或增大 `ggsave(..., width = ...)`。
- **序列标题叠在竖直脊骨线上：** 将 `label_layout` 改为 `label_layout_fixed(orientation = "horizontal", side = if (col == "left") "negative" else "positive", offset = 2.5)` 并配左 `hjust = 1`、右 `0`。
- **个别基因出现意料之外的虚线引线：** 这是 `segment_linetype = "auto"` 的正常提示，说明该基因位于骨架对侧；若希望统一实线，显式传入 `segment_linetype = "solid"` 即可。

## 横排 `axis = "x"` 模式下的外翼标签对齐规律 {#horizontal-labels}

一旦把桑基图旋转成**横向双排**（`coord_sankey(axis = "x")`），外翼标签的展开方向也会随骨架同步旋转 `90°`：**上方查询排**（`"left:<seq_id>"`）应把标签*向上*推离走廊，**下方目标排**（`"right:<seq_id>"`）则应把标签*向下*推离走廊。继续在 `label_layout_repel()` 或 `label_layout_fixed()` 内保持 `orientation = "horizontal"` 以利从左向右阅读，并配合上排 `vjust = 0`、下排 `vjust = 1`，使多行折行描述严格朝页边空白生长，绝不侵入中央流带！

## 在真实病毒蛋白组上平衡 `offset`、`padding` 与 `wrap` {#wrap-tuning}

参考四基因组旗舰案例 `case-sankey.R` 在 `4` 条噬菌体上排布 `16` 个完整蛋白名称的黄金参数组合：**`offset = 7`**（距骨架 `mm`）、**`padding = 1`**（标签框间距 `mm`）、**`fit = "wrap", wrap = 22, max_lines = 3`**，以及纤细柔和的引线 **`segment_linewidth = 0.18, segment_colour = "#767A73"`**。这组比例让每个名称稳稳紧跟所属 CDS，又避免了粗黑蜘蛛网似的干扰线条。如果画布从 `12 in` 收窄至 `8 in`，只需将 `wrap` 缩紧到 `16–18` 字符并略微减小 `column_gap`，折行文字块就能安稳留在左右两缘之内。

## 为什么筛选关键标签远胜过把字号缩成蚂蚁大小 {#label-curation}

千万别靠 `size = 1.6` 来强行塞下 40 个 `"hypothetical protein"` 标签。正确做法是：**在 `geom_gene()` 里完整保留全部 CDS 箭头**以忠实呈现基因组上下文，只在标签表里精选有生物学意义的标记基因（如 `!grepl("hypothetical|uncharacterized", anno, ignore.case = TRUE)`），同时维持舒适可读的字号（`size = 3.0–3.5`）。读者宁愿一眼看清五个干净利落的地标基因，也绝不想在四十个微不可辨的墨点里费力辨认！

## 确保 PNG、PDF 与 SVG 三端导出的标签同样锐利 {#label-export}

不同图形设备（普通 `png()`、`pdf()` 与 `svglite()`）对字体宽度的测算略有微妙差异。投稿前务必用**完全一致的目标设备与尺寸**调用 `measure_ggchord_layout(p, width = ..., height = ..., units = "mm", device = "pdf")`，就能提前揪出擦边裁切隐患，确保矢量稿与位图预览丝毫不差。

## 在 `geom_gene_label()` 上区分 `anchor = "tail"` 与 `"center"` {#gene-anchor-choice}

在 `coord_sankey()` 中把水平外翼标签连回竖直 CDS 箭头时，**`anchor = "tail"`**（见 `case-sankey.R`）会把每根折线引线优雅地锚定在箭头尾部外缘，避免戳穿尖锐箭头——当相邻两条对向基因“头碰头”排布时尤其干净利落。相比之下，**`anchor = "center"`**（`sankey-label-subset-elbow` 采用的默认模式）则最适合基因间距开阔的精选子集，让水平短引线直指每个基因实体正中。

## 桑基图字体排版定稿前的十秒钟快速巡检 {#typo-check}

把桑基图发给合作者审阅前，目光从上至下快速扫过**左右两翼外侧**：确认左列文字没有越界探进 `column_gap` 中央走廊流带、右列登录号没有蹭到画布右边缘、多行折行描述没有被 `max_lines` 生硬截断，以及每一根引线都毫无歧义地指回目标基因而未悄然跨过两条拥挤车道。保留 `segment_linetype = "auto"`，让跨脊骨引线诚实地以清爽虚线提示对侧归属！

当最终导出的桑基图承载超过 15 条折行基因名时，不妨借鉴旗舰案例 `case-sankey.R` 采用柔和的暖米纸底色（`#FFFCF5`）并配以低对比 `#767A73` 折线引线，这样密集文字无论在纸质期刊还是电脑 PDF 阅读器里都显得清爽耐看、毫无眩光疲劳。最后在主标题下方补上一句简明副标题交代源基因组与筛选口径，整张图的发表级质感便水到渠成。

日后若需为更窄的期刊栏宽返修插图，建议优先适度收紧 `wrap` 折行宽度与 `offset` 离轴偏移，而不是第一时间猛降字号，这样最终印刷成稿中的每一个基因名依然端庄易读、毫不费眼。

养成这一简单习惯，就能在各种期刊宽高比下让镜像双列两侧的文字同时保持干净清晰、毫不拥挤，省去反复手工挪动偏移的繁琐步骤。
