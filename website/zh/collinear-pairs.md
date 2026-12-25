在设计 PCR 引物、核查限制性酶切粘性末端或定位单碱基错配时，你往往需要**同时看清 DNA 双链的两条反平行链**以及精确的 5′ 与 3′ 末端。在 `coord_collinear()` 中，**`layout_pair()`** 会将单条已登记参考拆分为两条协同平行的轨道——分别代表 `"first"` 与 `"second"` 链成员——同时共享同一套 `1..L` 源坐标体系。

## 展开互补双链并标注交错的 EcoRI 酶切位点 {#pair-complement}

从一条 `18 bp` 的 DNA 序列出发。调用 **`as_ggchord_residues(..., alphabet = "DNA", pair = "complement")`** 会同时展开正链（`pair_member = "first"`）及其 Watson–Crick 互补链（`pair_member = "second"`），完好保留大小写与简并碱基。由于该准备器返回规范的 `ggchord_residue_df` 对象，`geom_residue(data = bases, inherit.aes = FALSE)` 会自动识别全部必需列。

叠加 **`layout_pair(gap = 3.2)`** 即可将双链对称排开，**`geom_cuts()`** 使用**碱基间真实边界（`boundary = 7`、`boundary2 = 11`）**标注 EcoRI 交错切口，**`annotation_seq_ends()`** 则自动绘制反平行 5′/3′ 封口线与极性标签：

{{example:collinear-pair-strands}}

仔细核对 EcoRI 切口坐标：`boundary = 7` 精准落在第一条链的*第 7 与第 8 碱基之间*（`G^AATTC`），`boundary2 = 11` 落在第二条链的*第 11 与第 12 碱基之间*（`CTTAA^G`）。使用碱基间边界（`0..L`）彻底避免了人为捏造 `7.5` 这类虚假小数坐标。

## 用 `layout_pair(order = ...)` 交换上下链显示顺序 {#pair-order}

默认状态下，`layout_pair()` 采用 `order = c("first", "second")`（主链在上、互补链在下）与 `orientation = c(1, -1)`，完全符合分子生物学教材习惯。传入 `order = c("second", "first")` 即可互换上下位置，而不会改变任何碱基编号或互补配对：

{{example:collinear-pair-order}}

留意 `annotation_seq_ends()` 会自动同步更新两端极性：下方子图中 `3' → 5'` 链移到了上方、`5' → 3'` 链移到了下方，每一列竖向碱基对依然严丝合缝。

## 用 `pair_member` 显式声明注释归属链 {#pair-member}

一旦在某条参考上启用了 `layout_pair()`，所有图层都严格遵循同一套归属契约，杜绝任何引物或 SNP 静默落错到另一条链上：

- **骨架图层（`geom_seq()` / `geom_seq_arrow()`）：** 省略 `pair_member` 时默认同时画出**两条**链线（仅展示碱基格时传入 `shape = "none"`，只想画单链时传入 `pair_member = "first"`）。
- **单链注释图层（`geom_gene()`、`geom_feature()`、`geom_primer()`、`geom_site()`、`geom_residue()`）：** 必须通过 `pair_member` 映射列或固定参数显式指定 `"first"`、`"second"` 或 `"both"`。未声明 `pair_member` 时函数会立刻报错。

下例演示用 `geom_primer()` 将正反向 PCR 引物分别精准挂载到两条互补链上：

{{example:collinear-pair-features}}

对照两支引物箭头：`Fwd`（`2–9`，`strand = "+"`）贴附在 `pair_member = "first"` 上，而 `Rev`（`16–23`，`strand = "-"`）干净贴附在 `pair_member = "second"` 上。

## 直观展示实测错配双链 {#pair-mismatch}

除了让 `pair = "complement"` 自动生成理想互补链，还可以向 `as_ggchord_residues(..., pair = second_seq, pair_order = "aligned")`（或 `"reverse"`）传入第二条实测序列字符串。搭配 `geom_site(aes(pair_member = pair_member))` 即可在受影响链上方精确标出单碱基错配位点（此处第 `6` 位 `G:A` 错配）：

{{example:collinear-pair-mismatch}}

## 严格区分碱基间边界（`0..L`）与残基编号（`1..L`） {#interbase-rules}

在分子生物学绘图中，最容易引发“差一位”错误的根源就是混淆**残基编号**与**酶切边界**。`ggchord` 在所有双链与环形视图中严格分离两者：

- **残基编号（`1..L`）** 指向具体的某一个核苷酸格（`A`、`T`、`G`、`C`）。第 `1` 位是第一个碱基，第 `L` 位是最后一个碱基。`geom_residue()`、`geom_site()`（SNP、错配、甲基化位点）与 `geom_primer()` 结合区间（`start <= end`）均使用残基编号。
- **碱基间边界（`0..L`）** 指向相邻两个核苷酸*之间*的磷酸二酯键。边界 `0` 位于第 `1` 位之前，边界 `7` 严格位于第 `7` 与第 `8` 位之间，边界 `L` 位于第 `L` 位之后。**`geom_cuts()`**（`boundary` 与 `boundary2`）始终采用碱基间边界，因此 EcoRI 的交错切口（`G^AATTC`）会精准落在键位上，绝不遮盖第 `7` 或第 `8` 位碱基字母。

由于 `layout_pair()` 让两条互补链在完全相同的 `1..L` 横轴上竖直对齐，读者可直接对着彩色碱基格一眼读出第一条链 `boundary = 7` 与第二条链 `boundary2 = 11` 之间那段 `4 nt` 的 5′ 粘性末端。

## 出版级 DNA 双链图的五条设计准则 {#duplex-tips}

1. **按标注密度合理调节 `gap`：** 纯碱基配对图取 `gap = 2.8–3.4 mm` 最紧凑清晰，上下碱基像梯级一样一眼配对；若需要叠加 `geom_primer()` 箭头或酶切注释，建议将 `gap` 放宽至 `4.2–5.5 mm`，避免箭头蹭到碱基文字。
2. **用 `geom_seq(shape = "none")` 让碱基格做主角：** 实线骨架横穿碱基色格会让 `A`/`T`/`G`/`C` 字母显得杂乱；隐藏骨架线后，彩色核苷酸格与反平行 `5'`/`3'` 极性封口线会形成非常利落的分子视觉轮廓。
3. **保留大小写与简并碱基语义：** `as_ggchord_residues(..., pair = "complement")` 忠实保留软屏蔽小写字母与 IUPAC 简并碱基（如 `R` 自动配对 `Y`，`N` 配对 `N`——`R`、`Y`、`N`），不会把未知碱基静默吞掉。
4. **始终显式声明 `pair_member`：** 不要依赖默认假设把 `geom_primer()` 或 `geom_site()` 放在上链。显式指定 `pair_member = "first"` 或 `"second"`（或映射 `pair_member` 数据列），才能确保实验方案里的每条寡核苷酸都精准对应其真实目标模板链。
5. **超长序列先开窗口再画碱基：** 当单栏 `160 mm` 画布上超过 `40–60 bp` 时，单个碱基字母会缩到难以辨认（`< 5 pt`）。将 `layout_sequences(windows = ...)`（`windows`）与 `layout_pair()` 组合使用，既能把焦点酶切位点放大到清晰可读，又能保留完整质粒的真实 `1..L` 坐标。

## `layout_pair()` 常见报错与排查 {#pair-errors}

- **注释层缺失 `pair_member` 报错：** 在 `geom_primer()`、`geom_site()`、`geom_gene()` 或 `geom_feature()` 中直接补充 `pair_member = "first"`、`"second"` 或 `"both"`，或在 `aes()` 中映射 `pair_member` 同名列。
- **反链坐标方向困惑：** 虽然 `orientation = c(1, -1)` 将下链标示为 `3' ← 5'`，但 `boundary` 与 `boundary2` 仍统一按左至右的 `0..L` 源坐标定义。
- **两条实测序列长度不等：** 向 `pair = second_seq` 传入自定义第二条链时，请确保两条序列长度同为 `ref` 中登记的 `L`；若有真实缺口，请显式用 `"-"` 占位，保证每一列竖向配对真实可信。

## `layout_pair()` 双链控制参数速查 {#pair-reference}

| 参数 | 所属函数 | 默认值 / 常用项 | 核心用途 |
| --- | --- | --- | --- |
| `pair` | `as_ggchord_residues()` | `"complement"` 或命名字符向量 | 自动生成互补链或传入实测第二条链 |
| `pair_order` | `as_ggchord_residues()` | `"aligned"` / `"reverse"` | 声明传入第二条链按正向还是反向对齐 |
| `gap` | `layout_pair()` | 物理 `mm`（默认 `2`） | 控制两条配对链轨道之间的垂直净距 |
| `order` | `layout_pair()` | `c("first", "second")` / `c("second", "first")` | 决定哪一条链成员排在上方 |
| `orientation` | `layout_pair()` | `c(1, -1)` | 忠实表达两条链的反平行极性 |
| `pair_member` | 注释图层 | `"first"`、`"second"`、`"both"` | 杜绝单链注释静默落错链 |
| `boundary`、`boundary2` | `geom_cuts()` | `0..L` 碱基间整数边界 | 诚实标记平口或交错酶切位置 |

此外，`layout_pair()` 在 `coord_collinear()` 中完整保留原始 `1..L` 残基坐标域，可放心与 `layout_sequences(windows = ...)` 结合使用——在更大的质粒或噬菌体基因组中直接放大单个酶切位点或引物退火区，查看双链碱基级细节。

## 引物设计、粘性末端与错配核验图的四步终检清单 {#pair-checklist}

将双链配对图放入实验方法部分或克隆方案附件前，建议快速对照完成以下四项核验：

1. **逐链核对 `5'` 与 `3'` 极性标注：** 在默认 `order = c("first", "second")` 下，上链应呈现 `5' → 3'`、下链呈现 `3' ← 5'`；一旦用 `order = c("second", "first")` 交换上下链，确认两端的极性标签也随之准确互换。
2. **数清彩色碱基格核验粘性末端长度：** 以 EcoRI（`G^AATTC`）为例，直接在画面上确认第一条链 `boundary = 7` 切线与第二条链 `boundary2 = 11` 切线之间恰好夹着 `4` 个未配对碱基（`A`、`A`、`T`、`T`）。
3. **核对引物箭头与模板链方向一致：** 结合于 `pair_member = "first"` 的正向引物应自左向右延伸（`strand = "+"`），而结合于 `pair_member = "second"` 的反向引物应自右向左延伸（`strand = "-"`）。
4. **控制单行碱基数量以保障印刷清晰度：** 在 `160 mm` 宽幅 PDF 上，每行双链展示 `12–40 bp` 最为舒展清楚（长质粒务必先用 `layout_sequences(windows = ...)` 开窗放大），确保每个碱基字母（`A`、`T`、`G`、`C`）都清晰达到 `>= 6 pt`，在电子屏与纸质清样上均毫不含糊。

## 为双链图优雅叠加刻度标尺与引物名称 {#duplex-polish}

把基础双链核验图打磨成期刊级插图时，可以按需控制以下三个收尾细节：第一，仅在读者确实需要核查精确位置时开启稀疏刻度（如 `scale_seq_continuous(breaks = seq(1, 24, by = 5))`），否则用 `guide = "none"` 隐藏刻度会让交错切口与四色碱基格更加清爽；第二，绘制带 `Fwd`、`Rev` 名称的引物退火图时，将 `geom_primer()` 放在外侧（`gap = 4.2`），并用 `geom_feature_label()` 或 `geom_primer_label()` 清晰标出引物名称、长度或退火温度，不压住下方的配对核苷酸。

此外，`geom_cuts()` 支持 `shape = "tick"`、`"arrow"` 及自定义配色（如赤陶色 `#B54F39`），在四色碱基背景下依然一眼可辨。如果还需要对照同一双链区段的野生型与突变型两份等位序列，只需把两个独立参考放进同一面板、同步启用双链配对并高亮错配位点，读者就能在上下两对梯级间瞬间完成变异比对。
