质粒图谱 `396 bp` 处的一个小记号，如果不区分概念很容易产生歧义：它究竟指**识别基序起点**、**引物结合区间**，还是**发生在两碱基之间的错位切口**？`ggchord` 严格分离序列搜索与绘图图层：**`find_restriction_sites()`** 与 **`find_primer_bindings()`** 扫描原始 DNA（原生尊重 `circular = TRUE` 跨原点闭合！），输出规范 S3 表直接交给 **`geom_cuts()`**、**`geom_primer()`** 与 **`geom_site()`** 绘制。

## 直接在真实质粒环上扫描并绘制引物与酶切位点 {#ring-scan}

直接从随包自带的 **`pUC19.fna`** FASTA 文件起步。在 `read_fasta_lengths()` 中设置 `keep_sequence = TRUE` 保留 DNA 序列，`find_restriction_sites()` 即可在闭环上精准定位 `EcoRI`、`BamHI` 与 `HindIII` 切口，`find_primer_bindings(..., primers = primer_catalog(), circular = TRUE)` 则会检出带真实 `5' → 3'` 方向的常用测序引物：

{{example:circular-primers-cuts-ring}}

感受一下强类型 S3 工作流的极致简洁：扫描器返回的 `cuts` 与 `primers` 直接喂给 `geom_primer(data = primers, id = "primers")` 与 `geom_cuts(data = cuts, id = "cuts")`，无需任何繁琐列名改造；分别搭配 `geom_primer_label(layer = "primers")` 与 `geom_cuts_label(layer = "cuts")` 就能零歧义地精确绑定标注！

## 放大多克隆位点检查引物延伸方向 {#binding}

接着使用 `xlim = c(370, 490)` 放大 `pUC19` 的 **`370–490 bp`** 多克隆区段。记录显示 `M13 fwd`（`379–395 bp`，`+` 链）与 `M13 rev`（`465–481 bp`，`-` 链）相对朝向克隆插入片段，尖头准确指向各自的 `5' → 3'` 聚合延伸方向：

{{example:circular-primer-sites}}

记住 `xlim` 仅执行视觉缩放而不丢弃上下文——刻度编号完整保留真实位置（`370..490`），方便直接对照实验室 Sanger 测序峰图核验引物位置！

## 在单碱基分辨率下读懂错位酶切边界 {#boundaries}

继续放大至 **EcoRI** 识别基序（`GAATTC`，跨 `396–401 bp`）所在的 **`394–403`** 区间。留意 `ggchord` 严格区分的两套坐标语义：

- **碱基单元坐标（`1..L`）** 定位单个碱基（`pos = 396` 指向识别序列第一个 `G`）。
- **碱基间切口边界（`0..L`）** 统计*切口之前的碱基个数*（`0` 位于第 `1` 个碱基之前）：上链切口恰好落在第 **`396`** 位碱基之后（`cut_top = 396`，位于 `G` 与 `A` 之间），下链切口落在第 **`400`** 位碱基之后（`cut_bottom = 400`，形成经典的 4 nt `5'` 粘性末端！）。若某酶切点未知，边界以 `NA` 诚实记录而不臆造。

{{example:circular-cut-detail}}

## 对比 `geom_cuts()` 的切口标记形状预设 {#cut-shapes}

默认模式下 `geom_cuts()` 采用 `shape = "tick"`，清晰分开上下双链的不同切口位置。经核对 `R/` 源码，`geom_cuts()` 支持 **`"block"`、`"diamond"`、`"arrow"`、`"lollipop"`、`"circle"` 与 `"tick"`**（不支持 `"line"`）。在 `pUC19 375–475 bp` 区间并排对比 `"tick"` 与 `"diamond"`：

{{example:circular-cut-shapes}}

放大观察**错位粘性末端**时（如 `circular-cut-detail`），优先选用 **`shape = "tick"`**；而在全质粒缩略概览图里，切换为 **`shape = "diamond"`** 或 **`"lollipop"`** 能让位点标记在远处依然醒目清晰！

## 酶切位点与引物控制参数速查表 {#cuts-table}

| 函数 | 关键参数 | 输出 / 用途 |
| --- | --- | --- |
| `read_fasta_lengths()` | `keep_sequence = TRUE`、`alphabet = "DNA"` | 保留原始 DNA 字符串供扫描器读取 |
| `find_restriction_sites()` | `enzymes = c(...)`、`circular = TRUE` | 返回含 `cut_top`/`cut_bottom` 的规范 `cuts` 表 |
| `find_primer_bindings()` | `primers = primer_catalog()`、`circular = TRUE` | 返回带链极性的规范 `primers` 表 |
| `geom_cuts()` | `shape`（`"tick"`、`"diamond"`、`"lollipop"`、`"block"`、`"arrow"`、`"circle"`） | 精准渲染双链酶切边界 |
| `geom_primer()` | `shape = "arrow"`、`position = position_offset(...)` | 绘制 `5' → 3'` 测序或 PCR 引物箭头 |

## 漏检位点、引物缺配与形状报错排查 {#cuts-troubleshoot}

- **报错 `cut shape must be block or diamond or arrow or lollipop or circle or tick`：** 将不支持的名称（如 `"line"`）替换为 `"tick"` 或 `"diamond"`。
- **跨原点 `L → 1` 的酶切位点未检出：** 调用 `find_restriction_sites()` 与 `find_primer_bindings()` 时务必显式传入 **`circular = TRUE`**（并标明 `as_ggchord_seq(..., topology = "circular")`）。
- **扫描器提示缺少 DNA 序列：** 请加 **`keep_sequence = TRUE`** 重读 FASTA——仅含 `seq_id` 与 `length` 的表绝不会暗中读盘搜索。
- **`396–450 bp` 多克隆位点上的酶名挤作一团：** 像 `circular-workflow-files` 那样，让 `geom_cuts_label()` 使用 `label_layout_repel(region = "inside", offset = 4)`，同时让 `geom_primer_label()` 使用 `region = "outside"`，将两类标注干脆地分到双链轨道内外两侧！

## 在真实克隆项目中一键筛选“单酶切”位点 {#unique-cuts}

做分子克隆实验设计时，最核心的问题往往不是“所有酶各自切在哪里”，而是**“哪些酶在整张质粒上*恰好只切一次*？”** 由于 `find_restriction_sites()` 对每次切割事件返回一行规范记录，筛选单酶切位点只需极简洁的两行 `dplyr`：`cuts |> dplyr::add_count(enzyme) |> dplyr::filter(n == 1)`。只把单酶切位点画在环上，既免去了`15` 条无用 `4` 碱基高频切口的视觉噪声，又让每个真正能用的克隆手柄一目了然！

## 检查自定义识别基序与甲基化标记 {#custom-patterns}

除了常用标准酶名（`enzymes = c("EcoRI", "BamHI", "HindIII", "PstI")`）外，`find_restriction_sites()` 还提供 **`patterns = ...`** 用于搜索自定义 IUPAC 识别基序（例如 CRISPR PAM、Dam 甲基化位点 `GATC` 或 Golden Gate ⅡS 型酶切位点），并显式记录 **`methylation = "unknown"`** 避免暗中隐藏假设。含简并碱基（`R`、`Y`、`N`、`W`、`S`）的基序也可直接匹配，无需手写繁琐正则表达式。

## 用 `unique_only` 与 `min_annealed_bases` 把关引物特异性 {#primer-options}

为新构建载体设计菌落 PCR 或 Sanger 测序引物时，`find_primer_bindings()` 原生内置两道透明防线：**`min_annealed_bases = 15L`**（滤掉过短的偶然随机匹配）以及 **`unique_only = TRUE`**（仅保留在闭环质粒上具有唯一无歧义结合位置的引物）。把两者结合使用，就能在真正下单合成引物*之前*先揪出非特异性副结合位点！

## 清晰区分 `5' → 3'` 引物箭头与编码基因的版式惯例 {#primer-visuals}

切忌让 `20 nt` 的测序引物在视觉上混进 `1,000 bp` 的编码基因里。推荐遵循清爽的空间分工：把引物固定画在双链轨道**外侧**（`position = position_offset(4)`），并选用克制的专属强调色（如示例 `circular-primers-cuts-ring` 与 `circular-workflow-files` 中统一采用的深紫色 `#762A83`）；而粗壮的 CDS 与启动子弧条则稳稳留在双链轨道**内侧**（`side = "inside"`）。这种内外隔离让人一眼就能核实测序覆盖范围。

## 为何 `geom_cuts()` 严格区分 `cut_top` 与 `cut_bottom` {#overhang-honesty}

许多传统质粒软件把整个 6 bp 识别位点粗暴压成一根中点竖线——读者根本看不出这个酶究竟切出 **`5'` 粘性末端**（`EcoRI`，`cut_top = 396 < cut_bottom = 400`）、**`3'` 粘性末端**（`PstI`，`cut_top > cut_bottom`）还是**平末端**（`EcoRV`，`cut_top == cut_bottom`）。`ggchord` 坚持将碱基单元坐标（`1..L`）与碱基间切口边界（`0..L`）彻底分开，因此在单碱基放大下能够精准呈现真实的粘性末端方向——做克隆连接与阅读框拼接校核时尤为可靠！

## 用 `find_restriction_sites()` 输出与琼脂糖凝胶电泳条带交叉核验 {#gel-digest}

湿实验同学最爱用的一招质检核对：在闭环质粒上跑完 `find_restriction_sites(seq_df, enzymes = "EcoRI", circular = TRUE)` 后，把切点坐标升序排好并计算首尾闭合差值（别忘了跨原点那条带子长度为 `(L - last_cut) + first_cut`！）。把算出的预期片段大小直接与实验室电泳胶图对照，就能一次性验证 FASTA 序列是否完整、质粒拓扑是否闭合、以及每个标注切点是否真实对应实验台上的切割结果！

## 用 `ggchord_fusion()` 把全质粒概览与 MCS 粘性末端特写并排呈现 {#fusion-zoom}

发表分子克隆策略时，最令人信服的版式莫过于用 **`ggchord_fusion()`** 将**全质粒引物与酶切概览**（图 A，如 `circular-primers-cuts-ring`）与 **单碱基 `394–403 bp` EcoRI 错位粘性末端特写**（图 B，如 `circular-cut-detail`）并排放在一起！图 A 交代插入片段在整张载体中的宏观位置，图 B 则精确证明阅读框拼接与 `5'`/`3'` 粘性末端配对无误。

## 读取真实引物库时需留意的四个边界情形 {#primer-edge-cases}

- **引物库里两个近似通用引物（如不同版本的 `M13 fwd`）命中同一位置：** 先按实验室实际订购的引物名称筛选 `primer_catalog()` 子集，避免两枚完全重合的引物箭头叠压在一起。
- **测序引物恰好跨越 `L → 1` 原点接缝：** 务必核实已显式传入 `circular = TRUE`，以免跨原点退火匹配静默丢失。
- **引物箭头碰上了相邻的多克隆位点酶名：** 坚持让 `geom_primer()` 与 `geom_primer_label()` 走 **`region = "outside"`**，让 `geom_cuts_label()` 走 **`region = "inside"`**——彻底的内外径向分流能让哪怕最繁忙的克隆盒也保持零撞字！
- **自定义简并酶切基序返回空表：** 确认 `patterns = ...` 中使用大写合法 IUPAC 碱基符号，并检查 `methylation` 或预期链向是否过滤掉了目标识别序列。

## 理解缺少精确切点数据时 `unknown_cut = "site"` 的保底语义 {#unknown-cut}

并非每一条自定义酶切模式或文献整理出来的识别序列都附带完整的正负链精确切点位置。在 `geom_cuts()` 中，`unknown_cut = "site"` 会在缺失链特异性切点坐标时如实退回到整个识别位点区间，避免位点被静默丢弃。在准备正式发表的克隆图谱之前，应当核查哪些记录触发了这一退回策略，确保读者不会把近似的识别框误认为是经过实验核实的黏性末端突出碱基。

## 调整 `anchor`、`gap` 与 `size` 清晰分离相邻多克隆位点切口 {#mcs-spacing}

在紧凑的多克隆位点区域里，短短 `60 bp` 内往往挤着六到十个单切点限制性内切酶。`geom_cuts()` 提供了 `anchor = c("start", "end")`、径向偏移 `gap` 和符号大小 `size`，让你能够把短刻度或菱形标记从双链骨架上适度拉开，同时不遮蔽下方真正的酶切碱基。如果相邻两个识别序列的重叠长度超过各自一半，与其强行在整环质粒主图上堆叠标签，不如搭配 `geom_cuts_label()` 或借助 `ggchord_fusion()` 给出放大插图，完整保留位点的真实先后顺序。

## 使用 `find_primer_bindings()` 参数实现可复现的引物核验 {#primer-match-modes}

`find_primer_bindings()` 默认采用 `match = "exact"`、`min_annealed_bases = 15L` 与 `set = "universal"`，用保守策略把实验质粒与通用测序引物逐一比对。当你在核验定点突变或带突出接头的自定义引物时（它们的 `5'` 端往往有意不与模板配对），务必明确关注 `3'` 端退火核心区，并同时检查 `unique_only` 过滤结果与 `circular` 环状拓扑跨越起点 `1` 时的衔接。把完整调用参数直接写在绘图脚本里，可以保证课题组其他成员拿同一份 FASTA 文件运行时，复现出完全一致的结合位点表与箭头方向。
