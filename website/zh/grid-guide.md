当比较分析一路下钻到单个核苷酸或氨基酸残基时，请从连带图和点阵图切换到 **`coord_grid()`**。图上的每一行对应一条序列，每一列代表一个离散位置，空位、点突变、共有序列条带与序列标识（logo）在每一个换行块中都保持严格竖向对齐。

## 向 `coord_grid()` 传入序列数据的三种规范方式 {#ordinary}

`ggchord` 在概念上严格区分未比对序列与多序列比对，同时保持绘图语法极度简洁。请按真实生物学证据选择最贴切的入口，切勿用虚构的短划线去凑齐不等长序列：

1. **普通未比对网格（`as_ggchord_grid()`）：** 每条序列都从局部第 `1` 位起步，绝不捏造空位或暗示跨行同源。直接传给 `ggchord(cells)` 即可。
2. **多序列比对（`as_ggchord_alignment()` 或 `read_aligned_fasta()`）：** 每个单元格同时记录比对列号 `column`，以及该行自身的一基源坐标 `pos`（空位 `"-"` 或 `"."` 记为 `NA`）。把比对对象直接传给 **`ggchord(aln)`**，无需手写 `aes()`。
3. **普通数据框：** 若从自定义 `data.frame` 出发，只需显式映射 `aes(seq_id = ..., pos = ..., letter = ...)`（或在 `geom_grid()` 上传入 `alphabet`），同样原生支持空位与任意单字符。

先看一张用 `as_ggchord_grid()` 构建的未比对启动子基序网格——三条不等长序列干脆利落地分别终止在第 `12`、`10` 与 `14` 位，没有任何伪造的空位短划线：

{{example:grid-unaligned}}

## 核心比对矩阵、共有序列、标识与自动换行 {#alignment}

现在将四条 DNA 序列组成的多序列比对（`as_ggchord_alignment()`）直接传给 `ggchord(aln)`，依次叠加 `geom_grid()`、`geom_consensus()` 与 `geom_logo()`。配合 `layout_grid(columns_per_line = 7, block_gap = 5)`，较长的比对会自动折成上下对齐的多段视图，同时在每一段下方保留真实列号刻度：

{{example:grid-basic-alignment}}

在每一个换行块中从下往上看，即可清晰读出这套分层语法：**`geom_grid()`** 绘制彩色残基方格与干净白底空位（`-`）；**`geom_consensus()`** 显示每列多数非空位字符（平票显示 `+`，全空位列显示 `-`）；而 **`geom_logo(method = "bits")`** 则按香农信息量缩放字母堆叠高度（同时支持 `method = "probability"` 与 `"count"`）。当超过 `90%` 的位点都与参考序列相同时，还可把 `geom_grid(reference = ...)` 切为点差模式（见 `3.8.5`）让突变位点瞬间跳出画面。

## 对比 `tile_text`、`tile` 与 `text` 三种呈现模式 {#representations}

在 `geom_grid()` 中，`representation` 参数让你能根据比对宽度自如切换信息密度。下面在同一段 `10` 列 DNA 比对上并排对比三种内置模式：**`"tile_text"`**（默认，色块配深色字母，最适合 `10–40` 列细读）、**`"tile"`**（无文字纯色条带，最适合 `100–300` 列宏观鸟瞰）与 **`"text"`**（纯白底彩色字母，最适合克制清爽的期刊排版）：

{{example:grid-representation-modes}}

留意一个实用分工：`"text"` 模式直接消费 `scale_colour_residue()`（给字符本身上色），而 `"tile_text"` 与 `"tile"` 则消费 `scale_fill_residue()`（给背景单元格填色）。在对比模式时同时挂上这两条标度，就能确保各面板配色完全统一。

## 合理控制窄格溢出 `overflow` 与 `gap_chars` {#overflow-gap}

经直接核对 `man/geom_grid.Rd`，`geom_grid()` 默认采用 `gap_chars = c("-", ".")` 与 `overflow = "tile"`。每当一段 `80` 列宽的比对被塞进窄小的期刊单栏 PDF、单元格细得根本容不下字母时，`overflow = "tile"` 会优雅退回到干净的彩色方块，绝不硬印成糊成一团的重叠黑字！如果需要在独立文字层上直接隐藏过挤字符，也可调用 `geom_residue_text(overflow = "hide")`。

## 分清何时用 `as_ggchord_grid()`，何时用 `as_ggchord_alignment()` {#grid-vs-aln}

展示从未做过多序列比对的原始基序、启动子框、CRISPR 间隔序列或引物清单时，请选用 **`as_ggchord_grid()`**——每一行都诚实从第 `1` 位起步展示自身碱基，绝不凭空暗示同源。而当各列确实代表 MAFFT、MUSCLE、Clustal 或结构比对推断出的**真实进化同源位点**时，再使用 **`as_ggchord_alignment()`**（或 `read_aligned_fasta()`），并同步解锁 `geom_consensus()`、`geom_logo()`、`alignment_statistics()` 与 `coord_space = "source"` 跨空位高亮。

## 保持 `ggchord()` 与 `geom_grid()` 简洁的五个好习惯 {#minimal-grid}

1. **直接传规范对象 `ggchord(aln)`：** 从 `as_ggchord_alignment()`、`as_ggchord_grid()` 或 `read_aligned_fasta()` 出发时，省去繁琐的 `aes(seq_id = ..., pos = ..., letter = ...)` 重复映射。
2. **字母已明示残基时隐藏冗余图例：** 格内已印有清晰字符时，可在 `scale_fill_residue()` 里加上 `guide = "none"` 让版面更清爽。
3. **宽比对及时折行：** 超过 `30–40` 列时用 `layout_grid(columns_per_line = 30)` 折行，保住舒适方格比例。
4. **坚持 `coord_grid(ratio = 1)`：** 正方形格子能让文字与 `geom_logo()` 比例协调自然。
5. **忠实对待空位语义：** 切忌为了强行调用 `geom_consensus()` 而给未比对序列末尾硬补 `"-"`。

## 为什么 `geom_grid()` 刻意用白底短线区分真实空位 {#gap-cells}

自制比对图常犯的一个毛病，是把 `"-"` 空位涂成显眼的深灰或黑色方砖，反而与保守残基抢戏。`ggchord` 默认用干净白底配居中短横渲染空位，让真实的进化缺失自然读作彩色保守块里的*缺口*——哪怕面对数十条序列，视线扫过也能瞬间捕捉到谱系特异性插入缺失。

## 新手绘制第一张序列网格图的常见排查 {#grid-guide-troubleshoot}

- **给未比对网格加 `geom_consensus()` 时报错：** `geom_consensus()` 要求输入经过比对的同源列（`as_ggchord_alignment()`），不能直接用于 `as_ggchord_grid()`。
- **宽比对里字母自动消失变成纯色块：** 单元格过窄时 `geom_grid()` 按 `overflow = "tile"` 优雅降级——用 `layout_grid(columns_per_line = 25–35)` 折行或适当加宽 `ggsave()` 即可恢复文字。
- **设为 `representation = "text"` 后文字仍是黑色：** 纯文字模式需使用 `scale_colour_residue()` 而非 `scale_fill_residue()`。
- **序列长度异常或出现意外符号：** 确认 `gap_chars` 已覆盖比对器输出的空位字符（默认同时支持 `"-"` 与 `"."`）。

## 从极简比对草图一步步迈向出版级网格图 {#grid-roadmap}

把 `coord_grid()` 想象成一叠秩序井然的积木：从输入对象起步（`as_ggchord_alignment()` → `geom_grid()`），用 `layout_grid()` 排好行序与折行，用 `scale_fill_residue()` 赋予清晰的生化配色，再用 `geom_consensus()`、`geom_logo()` 与 `alignment_statistics()` 提炼列统计，最后按需叠加 `geom_feature()` 跨空位高亮或 `layout_track()` 四侧轨带，并用 `diagnose_ggchord()` 核验边距。

## 尽早拦截多序列比对长度不一致的输入错误 {#unequal-len-guard}

与欣然接纳不等长序列（如上例 `12`、`10`、`14` 碱基）的 `as_ggchord_grid()` 不同，`as_ggchord_alignment()` 会严格校验每条比对序列都具有**完全相同的列数**！如果某条序列在编辑过程中不小心少了一个末尾短划线，`ggchord` 会立刻报错中止，绝不让后续所有列悄悄错位。

## 配色前先确认 `alphabet` 参数与真实分子类型一致 {#alphabet-verify}

从字符向量构建网格时，务必显式写明 `alphabet = "DNA"`、`"RNA"` 或 `"AA"`。正确声明 `"AA"` 能避免 `E`、`L`、`M`、`W` 等氨基酸在 DNA 标度下被错染成灰色 `na.value` 缺失块，同时确保香农信息量按 `log2(20)` 而非 `log2(4)` 准确计算。

## 为什么在单碱基尺度上离散网格比平滑曲线更诚实 {#discrete-honesty}

平滑折线适合展示兆碱基尺度的 GC% 起伏，却会抹平序列进化的真正最小单位——单个核苷酸替换或单个活性中心残基变异。在 `coord_grid()` 中，每个单元格为唯一一个字符保留等宽几何空间，绝不在 `A` 与 `G` 之间做虚假插值，也绝不把单密码子缺失平滑掉。正是这种毫不妥协的离散保真度，让酶催化机制图与临床突变报告都离不开序列网格图。

## 使用 `alphabet = "RNA"` 规范绘制 RNA 比对网格 {#rna-alphabet}

分析 tRNA 反密码子环、核酶或病毒茎环时，请在 `as_ggchord_alignment()` 或 `read_aligned_fasta()` 中显式传入 `alphabet = "RNA"`。尿嘧啶 `U` 会在 `scale_fill_residue("RNA")` 标度与序列标识中自然替换胸腺嘧啶 `T`，搭配分子内配对弧线（见 `3.8.7` 的 `geom_link_line(route = "arc")`）即可把经典茎环配对直接架在碱基上方。

## 从普通数据框构图时显式标明 `aligned`（`TRUE` / `FALSE`） {#plain-aligned}

如果分析流程直接传入自定义长表、并未经过 `as_ggchord_alignment()` 或 `as_ggchord_grid()`，那么 `geom_grid()` 与 `geom_consensus()` 都提供了显式的 `aligned` 开关。设为 `aligned = TRUE` 表示你承诺列号确实代表同源位点；保持 `aligned = FALSE` 则能防止误把未比对原始序列拿去做跨行共有统计。

## 坚持 `ratio = 1.0` 避免残基字母被压扁或拉瘦 {#square-typography}

像 `W`、`M`、`Q`、`G` 这类较宽或带尾巴的字母，放在端正正方形格砖（`coord_grid(ratio = 1.0)`）里最为舒展清晰。面对 `50` 列较宽比对时，切忌为了硬塞一行而随意设为 `ratio = 3`——改用 `layout_grid(columns_per_line = 25)` 优雅换行，才是保住字形比例与舒适阅读体验的正道。

## 构造网格对象后顺手执行的两秒体检 {#grid-obj-qc}

在急着叠加标识、共有行与四侧轨带之前，不妨先在控制台用 `head(cells)` 或 `dim(aln)` 检查一眼维度与字母表（`"DNA"`、`"RNA"` 或 `"AA"`）。花两秒确认序列数与列数无误，就能避免一连串下游图层报错。
