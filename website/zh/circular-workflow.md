直接从原始序列文件构建可复现的单环质粒图或同心多环演化比较，正好串联起 `3.6` 的全部核心能力：**用 `find_kmer_matches()` 自动发现共享同源块**、**选用合适的主题预设（`plasmid` / `minimal` / `dark`）**、**基于 `pUC19.fna` 完成端到端扫描出图**，以及**在投稿导出前完成程序化布局审计**。

## 用 `find_kmer_matches()` 直接从 DNA 序列发现同源模块 {#kmer-compare}

在比较实验室常见近缘质粒（如 `flagship_circular_example` 中的 `pUC19`、`pBluescript II SK(+)` 与 `pcDNA3.1(+)`）却尚无外部 BLAST 文件时，**`find_kmer_matches(q, s, k = 19L, strand = "both")`** 能在一秒内直接于 R 中找出精确的 19-mer 匹配。按对角线分箱聚合后即可直接喂给同心 `geom_link_ribbon()`：

{{example:circular-kmer-compare}}

细看这张真实 19-mer 比较图的清晰层次：**超过 2,000 条精确命中**以亮黄色串联 `pUC19`（内环）与 `pBluescript II SK(+)`（中环）的保守克隆骨架，而右上走廊还浮现出一簇深紫色的较短共享区段。记牢精确函数签名：`find_kmer_matches()` 接受 `(query, subject = NULL, k, alphabet = "DNA", strand = "auto", max_matches = 5000000)`——最小支持数阈值应在之后用 `dplyr::group_by()` + `filter(n() >= 80)` 透明筛选，切勿臆测不存在的 `min_len` 参数！

## 对比三套预设主题：`theme_ggchord_plasmid()`、`minimal()` 与 `dark()` {#themes}

主题**只影响非数据外观**——画布底色、字体排版、刻度线色彩与留白——绝不改动任何环形特征坐标：

{{example:circular-themes-compare}}

按目标发布场景选用预设：

- **`theme_ggchord_plasmid()`（左图）：** 纯净白纸画布搭配克制刻度线条，专为环状载体图谱与期刊补充材料调校。
- **`theme_ggchord_minimal()`（中图）：** 极致精简的留白美学，适合探索性 HTML 报告及多面板 `ggchord_fusion()` 拼图。
- **`theme_ggchord_dark()`（右图）：** 深石板灰演示底色，在大会 PPT 或海报大屏上格外抓眼——别忘了显式提亮双链轨道色（如 `colour = "grey75"`）以保持边缘锐利！

## 基于真实 `pUC19.fna` 完成端到端单环扫描工作流 {#from-files}

把文件读入、环状拓扑声明、酶切扫描、引物匹配、内外分离标注与环心标题拼装起来，只需不到 20 行就能直接从硬盘绘出一幅干净可复现的 `pUC19.dna` 质粒图谱：

{{example:circular-workflow-files}}

欣赏这幅成图里清晰克制的分工：**`primers`**（`pBRforEco`、`M13/pUC Reverse`、`L4440`、`Amp-R`）通过 `region = "outside"` 沿外圈水平舒展，**`cuts`**（`EcoRI`、`BamHI`、`PstI`、`HindIII`）则通过 `region = "inside"` 整齐收拢在内圈——`360°` 全周零碰撞，每一个坐标都严格溯源至 `extdata/tutorial/pUC19.fna`！

## 环图与多环图发表级端到端检查表 {#workflow-checklist}

| 阶段 | 推荐函数 | 核心核验要点 |
| --- | --- | --- |
| 1. 读入 DNA 与拓扑 | `read_fasta_lengths(..., keep_sequence = TRUE)` + `as_ggchord_seq(topology = "circular")` | 保留原始 DNA 供扫描器使用并包裹 `L → 1` |
| 2. 搜索 / 序列比较 | `find_restriction_sites()`、`find_primer_bindings()`、`find_kmer_matches()` | 单环必传 `circular = TRUE`；显式记录 `k` 与阈值 |
| 3. 排序与分环 | `layout_sequences(order = ...)` + `layout_ring()` | 显式声明由外向内顺序；最内环禁传 `gap` |
| 4. 图层与注释 | `geom_seq(shape = "double")`、`segments`、`position_lanes(order = "priority")` | `primers` 外放、`cuts` 内放，彻底错开 |
| 5. 审计与导出 | `measure_ggchord_layout()`、`diagnose_ggchord()`、`ggsave()` | 在精确投稿尺寸下确认 `issues = 0` |

## 环形工作流常见报错排查 {#workflow-troubleshoot}

- **`find_kmer_matches()` 报错 `unused argument (min_len = ...)`：** 请在调用 `find_kmer_matches(q, s, k = 19L, strand = "both")` 之后用 `dplyr::group_by()` + `filter(n() >= ...)` 透明过滤对角线簇大小。
- **跨第 `1` 位碱基的 `pUC19` 酶切位点漏检：** 确认同时设置了 `as_ggchord_seq(topology = "circular")` 与 `find_restriction_sites()` 中的 `circular = TRUE`。
- **多环质粒把 `"Inner"` 排到了 `"Outer"` 外侧：** 显式传入 `layout_sequences(order = c("Outer", "Middle", "Inner"))`（或 `seq_groups(order = ...)`）。
- **深色主题下双链轨道几乎隐形：** 显式提亮骨架颜色（`colour = "grey75"` 或 `"grey85"`），并同步在 `theme()` 中调亮 `geom_seq_label_circle_center()` 文字。

## 根据序列分化度合理调校 `find_kmer_matches()` 的 `k` 值与簇阈值 {#kmer-tuning}

精确 k-mer 匹配完美衔接了轻量教学小例与重量级外部 BLAST 管线。按预期序列相似度科学选取 `k` 与对角线支持度阈值：

- **高度近缘的质粒骨架（`> 98%` 一致性，如实验室载体家族）：** 取 `k = 19L` 至 `25L` 配 `strand = "both"`，一秒之内即可得到几乎零噪声的锐利共线性块（`case-circular-rings.R` 正是采用 `k = 19L`、每簇命中 `>= 60–80`）。
- **中度分化的噬菌体或质粒亲戚（`85–95%` 一致性）：** 将 `k` 降至 `11L`–`15L` 并放宽对角线分箱（`round(diag / 20)`），以便捕捉被少量点突变打断的保守模块。
- **远缘基因组（`< 80%` 一致性）：** 请切换至外部 **`BLAST`** 或 **`MUMmer`**，再通过 **`read_blast()`** 或 **`read_mummer()`** 读入结果，切勿强求精确 k-mer 承担超出其灵敏度极限的任务！

## 在 `find_kmer_matches()` 中务必开启 `strand = "both"` 以免漏掉倒位 {#kmer-strand}

比较可能存在模块翻转的工程载体时（例如 `pBluescript II SK(+)` 与 `pcDNA3.1(+)` 之间经典的 `429 bp` **`f1 ori` 倒位**），务必显式传入 **`strand = "both"`**！若误传 `strand = "forward"`，所有反向倒位模块都会悄无声息地消失，很容易让读者把真实的倒位事件误判为片段缺失！

## 在版本化脚本中用 `read_genbank()` 或 `read_fasta_lengths()` 读入 `.fna`/`.gb` {#repro-files}

把未经改动的原始 `.fna`/`.gb` 载体文件妥善放在独立的 `data/` 目录中，在脚本末尾明文记录 `ggchord` 版本号、过滤阈值（`k`、`min_hits`、`min_len`）与最终 `ggsave()` 尺寸，并在分享前按目标 PDF 跑一次 `diagnose_ggchord()`。日后审稿人若要求补标一个 `PstI` 或 `SpeI` 酶切位点，只需在 `enzymes = c(...)` 里加一个名字，两秒钟即可重现一模一样的出版级图谱！

## 浏览 13 个真实实验室质粒载体的完整脚本目录 {#catalog-pointer}

熟悉完 `3.6.1–3.6.11` 的全部单环与多环机制后，随时可在左侧 `3.6` 导航栏展开折叠的 **`plasmid-catalog`** 目录，查阅 `pSB1C3`、`pUC19`、`pBR322`、`pBluescript II SK(+)`、`pET`、`pETDuet-1`、`pDONR`、`pcDNA3.1(+)`、`pTRE`、`pTRIPZ`、`pCAMBIA`、`pEarleyGate` 与 `Cas9` 等 13 种真实载体的完整发表级脚本。

## 保持原始 DNA 序列读入快速且百分之百可审计 {#fasta-audit}

使用 **`read_fasta_lengths(..., keep_sequence = TRUE)`** 读入原始 `.fna` 质粒文件供 `find_restriction_sites()`、`find_primer_bindings()` 或 `find_kmer_matches()` 使用时，建议先检查一眼返回的长度、`seq_id`（确认与 GenBank/Addgene 记录一致且无多余尾随空格）与合法碱基字符。请放心，`ggchord` **绝不会在绘图中偷偷修改、补齐或自动翻转你的 DNA 序列**——每一处酶切位点、引物箭头与 19-mer 模块都严格可溯源至硬盘上未改动的原始文件。

## 在 `find_kmer_matches()` 与外部 `read_blast()` 之间做出明智选择 {#kmer-vs-blast}

- **首选 `find_kmer_matches()`：** 对比近缘工程克隆载体且不想依赖外部比对工具时最轻量高效（`pUC19` / `pBluescript II SK(+)` / `pcDNA3.1(+)` 在 R 内耗时 `< 1 s`！）。
- **改用 `read_blast()` / `read_mummer()`：** 当序列存在明显分化（`< 85%` 一致性）、编码框内含插入缺失，或面对数兆碱基大染色体时，带空位的局部比对结果远比精确 k-mer 更完整准确！

## 投稿前单环与多环工作流的五项收官核查 {#final-circular-check}

提交最终质粒或同心多环 PDF 前，按顺序花半分钟核完五件事：确认所有 DNA 扫描器均已传入 `topology = "circular"` 与 `circular = TRUE`；确认跨原点特征已改用 `segments` 列表列而非 `start = 1, end = L`；确认每张多环图都显式写了由外向内的 `layout_sequences(order = ...)`；在精确投稿 PDF 尺寸下确认 `diagnose_ggchord()` 报告 `issues = 0`；最后扫一眼灰度预览，确保正负链、模块与定量轨带不依赖纯色彩也能层次分明。

## 在 `find_kmer_matches()` 中正确选择 `alphabet = "DNA"` 或蛋白字母表 {#kmer-alphabet}

完整签名 `find_kmer_matches(query, subject = NULL, k, alphabet = "DNA", strand = "auto", max_matches = 5000000)` 把核酸与氨基酸的同源种子搜索统一进同一套简洁管道里。对于质粒比较，选择 `alphabet = "DNA"` 并将 `k` 设在 `11` 到 `15` 之间，能在速度与灵敏度之间取得均衡；而 `strand = "auto"` 会在 DNA 输入下自动同时扫描正向链与反向互补链。把种子匹配聚合成宽幅同源连带之前，务必先核查返回的链向列与匹配密度，避免意外混入的反向重复片段被误标为正向共线性。

## 筛查大型细菌染色体时合理控制 `max_matches` 上限 {#kmer-max-matches}

在数兆碱基规模的细菌染色体或低复杂度串联重复区上，过短的 `k`-mer 会引发组合爆炸。`find_kmer_matches()` 设有 `max_matches = 5000000` 的安全上限，正是为了防止误设过小的 `k` 悄悄耗尽内存。如果在真实染色体比对中触及了这一上限，应当适当增大 `k`（例如从 `11` 提到 `17` 或 `21`），或先在上游过滤明显的高重复同聚物区段；对于更大规模的全基因组比对，则建议交由 MUMmer 或 BLAST 等专用比对器完成，再用 `read_mummer()` 或 `read_blast()` 将结果读入 ggchord。

## 将原始序列、软件版本与绘图脚本一起归档保证可复现 {#workflow-archive}

规范可发表的环状质粒工作流，绝不为了美化标签或删掉一条噪声重复去手工篡改原始 `.fna` 或 `.gb` 文件。正确的做法是将原始序列原封不动保存在专门的 `data-raw/` 或 `examples/` 目录中，把每一次过滤、链向规范化与标签筛选都显式写成 R 脚本里的 `dplyr` 步骤，并在导出最终矢量 PDF 与 PNG 时同步记录 `sessionInfo()`。半年后进入审稿返修阶段时，哪怕需要临时补上一条新的测序引物，重绘整张完全一致的质粒图谱也只需要几秒钟，而不必苦苦回想当初手动改过哪里。

## 使用 `theme_ggchord_plasmid()` 导出前做快速视觉自检 {#theme-qa}

在最终保存前的五秒钟，先切换核对一遍 `theme_ggchord_plasmid()` 并快速检查四项基本功：整张图保持协调的 `1:1` 宽高比且圆环没有被压扁；所有外圈标签在目标 `ggsave()` 尺寸下都完整留在面板边界之内；图例标题写明了清晰单位或类别且没有多余重复前缀；质粒起点（`1 / L`）与当前 `start_angle`、`direction` 的组合读起来干净自然。养成这个极简的收尾习惯，就能让临时探索图稳定升级为可直接投稿的成图。
