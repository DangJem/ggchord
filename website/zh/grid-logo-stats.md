序列标识（logo）与保守性柱状轨带的可信度，完全取决于背后信息论统计是否透明严谨。本节深入拆解 **`geom_logo()`** 的小样本校正（`correction = TRUE`）、**`alignment_frequencies()`** 以及支持行列双维度的 **`alignment_statistics()`**，让你画出的每一根比特柱与`%` 保守度条都有据可查。

## 直观对比 `geom_logo(method = "bits")` 的小样本校正开关 {#logo-correction}

当比对中仅仅只有 `N = 4` 条蛋白序列时，未经校正的香农熵会系统性*低估*真实群体多样性——让本来颇有变异的位点在比特图上显得虚高！开启 **`correction = TRUE`** 会引入经典的 Schneider–Stephens 小样本校正项 `e_n`，在样本量较少时诚实地压低比特高度。下面在同一段 `4` 序列蛋白上并排对比 `correction = FALSE`（上）与 `correction = TRUE`（下）：

{{example:grid-logo-correction}}

清晰可见：开启 `correction = TRUE` 后，哪怕完全一致的列也从接近 `4.3` 比特诚实回落到 `~2.0` 比特！当序列数量足够大（`N >= 50`）时，校正项会自动趋近于零——因此展示 `N = 4–15` 小样本家族时，开启 `correction = TRUE`更能防止夸大保守程度。

## 将香农熵转化为直观的 `0–100%` 保守度柱状轨带 {#stats-bars}

调用 **`alignment_statistics(aln, margin = "column")`** 即可一次性拿到整洁的逐列统计表，内含 `n_total`、`n_gap`、`n_nongap`、`occupancy`、`gap_fraction`、`consensus`、`majority_count`、`majority_fraction`、`entropy` 与 `information_content`！只需将 `entropy` 按 `log2(20)` 归一化（`100 * (1 - entropy / log2(20))`，DNA 则除以 `log2(4)`）转化为百分比，即可直接接入 **`geom_track_col()`** 与 `scale_fill_signal()`：

{{example:grid-stats-bars}}

画面层次极为明朗：第 `4`、`5`、`7` 这三处略带替换的列瞬间下凹并转为青绿与深蓝，其余十三列完全保守的位置齐刷刷亮起 `100%` 暖黄！同时借助 `scale_for(..., tracks = "cons")`，顶部的 `fill` 色标与 `y` 轴被严密隔离在轨带内部，绝不干扰下方的 `clustalx_static` 矩阵配色。

## 牢记 DNA 与蛋白质香农信息量理论上限 {#bit-ceilings}

| 字母表 | 符号数（`s`） | 最大熵 / 比特上限 | 归一化 `%` 保守度公式 |
| --- | --- | --- | --- |
| `"DNA"` / `"RNA"` | `4`（`A,C,G,T/U`） | `log2(4) = 2.00` 比特 | `100 * (1 - entropy / log2(4))` |
| `"AA"`（蛋白） | `20` 种标准氨基酸 | `log2(20) ≈ 4.32` 比特 | `100 * (1 - entropy / log2(20))` |

## 妥善处理全空位列产生的 `entropy = NA` {#all-gap-na}

当某一列全是空位、不含任何真实残基时，`alignment_statistics()` 会诚实返回 **`entropy = NA`** 与 **`information_content = NA`**，绝不会假装它 `100%` 保守！在制作保守度轨带时，请优先检查 `NA` 是否应保持为 `NA`（留空不画柱条最诚实），或改为 `0` 占用率（`geom_track_col(aes(y = 100 * occupancy))`）。

## 用 `alignment_frequencies()` 提取逐列字符频数明细表 {#freq-api}

如果 `geom_logo()` 里某一列的堆叠比例让你感到意外，直接调用 **`alignment_frequencies(aln)`** 即可查出该列每个字母的原始频数与频率。默认 `require_alignment_id = TRUE` 还能防止你误把两份毫不相干的比对混在一起统计！

## 切换 `margin = "row"` 计算单序列质量控制指标 {#row-margin}

把 `alignment_statistics()` 里的 `margin = "row"` 打开，即可瞬间从纵向列保守度切换到横向**单序列质控指标**：精确的 `n_nongap` 非空位长度、`gap_fraction` 空位比例以及单序列组成熵！这些结果可直接喂给 `side = "left"` 与 `side = "right"` 行轨带（见 `3.8.8`），一眼揪出过短或低质量片段。

## 在 `"probability"`、`"bits"` 与 `"count"` 标识高度间选型 {#three-logo-modes}

开展基序发现与催化活性位点论证时首选 **`"bits"`**（样本数 `N < 30` 时强烈建议开启 `correction = TRUE`）；在高度可变区域（如抗体 CDR 环）横向对比各氨基酸占比时选 **`"probability"`**；而在原始数据质控、希望高度直指精确序列计数时，则选用 **`"count"`**。

## 构建 `geom_logo()` 前警惕重复冗余序列拉偏频率 {#dedup-logo}

如果直接从公共数据库下载的比对里混入了 `18` 份几乎相同的过采样克隆、却只有 `2` 条远缘同源蛋白，那么 `geom_logo()` 与 `alignment_statistics()` 必然会严重偏向占多数的那一支！在把高比特柱解读为普适进化约束之前，务必先按 `90%`/`95%` 去冗余并在图注里诚实说明采样组成。

## 在边缘空位列中结合 `entropy` 与 `occupancy` 解读保守度 {#entropy-plus-occ}

试想一列里有 `19` 条序列都是 `-` 空位、只有唯一 `1` 条序列填着 `A`：尽管 `95%` 的格子都是空的，它的非空位熵仍等于 `0`，直接算 `1 - entropy / log2(20)` 会得出令人误解的 **`100%` 保守**！遇到边缘稀疏空位列时，务必把 `occupancy` 与 `entropy` 结合起来（例如保守度乘以 `occupancy`）。

## 标识缩放与比对统计的常见报错排查 {#stats-troubleshoot}

- **保守度柱子异常超出 `100%` 或跌破 `0%`：** 确认 DNA 比对将 `entropy` 除以 `log2(4)` 而非 `log2(20)`，蛋白质再除以 `log2(20)`。
- **开启 `correction = TRUE` 后小样本 logo 明显变矮：** 这是完全正确且诚实的数学校正——`4` 条序列不足以证明 `4.32` 比特的绝对保守！
- **某一列标识完全空白：** 检查该列是否全由 `gap_chars` 空位符组成。
- **未比对表被 `geom_logo()` 或 `geom_consensus()` 拒绝：** `geom_logo()` 需要已比对输入（`as_ggchord_alignment()`）或预计算频率表；`geom_consensus()` 拒绝未比对的 `as_ggchord_grid()` 表，除非显式指定 `aligned = FALSE`。
- **保守度轨带配色冲掉了比对矩阵颜色：** 把轨带 `fill` 与 Y 轴标度显式包在 `scale_for(..., tracks = "cons")` 里。

## 分清 `majority_fraction` 与 `majority_frequency` 的细微差异 {#maj-cols}

在 `alignment_statistics()` 输出中，**`majority_fraction`** 的分母是 **`n_total`**（含空位，适合衡量全列主导性），而 **`majority_frequency`** 的分母是 **`n_nongap`**（剔除空位，严格对应 `geom_logo(method = "probability")`！）。写论文正文时先看清列名定义，就能杜绝文字占比与 logo 高度对不上的小尴尬。

## 理解 `correction = TRUE` 小样本校正项 `e_n` 的直觉 {#schneider-stephens}

对于样本量为 `N`、字母表大小为 `s`（DNA 为 `4`，蛋白为 `20`）的比对，有限抽样误差会给香农熵引入约 `e_n`（`e_n = (s - 1) / (2 * ln(2) * N)`）的偏低估计。在 `4` 条 DNA 序列里，`e_n` 约扣减 `0.54` 比特；在 `4` 条蛋白序列里，它甚至要扣减近 **`3.4` 比特**！这个悬殊差异清楚说明：展示小样本蛋白家族时开启 `correction = TRUE`，能诚实地避免把样本不足伪装成铁板钉钉的保守结论。

## 读懂 `geom_logo()` 单列内部的字母堆叠顺序 {#stack-order}

在 `geom_logo()` 的每一列中，出现频次最高的残基总是字形最大并稳居最顶端（与下方 `consensus` 行精准呼应），次高频替代残基按真实比例依次向下叠放。如果两个字母恰好平票（如活性口袋边缘的 `D` 与 `E`），两者就会以完全等高的字形并立——比单看 `geom_consensus()` 信息量大得多。

## 将 `alignment_statistics()` 结果整理为可核查附表 {#stats-tables}

`alignment_statistics(aln, margin = "column")` 算出的 `col_stats` 不仅能驱动矩阵上方的 `geom_track_col()` 柱条，本身就是一份极好的定量附表。审稿人无需拿尺子在 PDF 上目测柱高，就能直接查阅正文中每个催化位点的精确 `n_nongap`、`gap_fraction`、`consensus`、`entropy` 与 `information_content`。

## 并用保守柱与 `geom_logo()` 时保持主次清晰 {#cons-vs-logo}

别忘了 `geom_logo(method = "bits")` 与香农熵保守度柱条其实刻画着高度相关的信息！如果希望在有限版面里提供最大正交信息量，把 **`geom_logo(method = "probability")`**（展示精确残基占比）与 **`conservation %` 柱轨** 组合起来，既不会重复表达同一组起伏，又能同时读出“有多保守”和“具体有哪些替换”。

## 出版前检查 `n_ambiguous` 与 `n_stop` 提前排查异常残基 {#ambig-stop}

`alignment_statistics()` 返回表里还藏着两列极实用的质检哨兵：**`n_ambiguous`** 专门揪出意料之外的 `N`/`X` 模糊占位符，**`n_stop`** 则能第一时间暴露可能源自假基因或移码翻译错误的内部终止密码子 `*`！绘图前顺手跑一次 `sum(stats$n_ambiguous) + sum(stats$n_stop)`，就能把隐藏脏数据提前拦在发表图之外。

## 保持 `geom_logo()` 与 `alignment_statistics()` 的 `gap_chars` 一致 {#gap-chars-sync}

现代比对软件普遍用短横（`"-"`）表示空位，而部分老式 Pfam 文件会用点号（`"."`）。`geom_logo()` 与 `alignment_frequencies()` 默认均使用 `gap_chars = c("-", ".")`；如果你的数据里出现其他空位占位符（如 `"~"`），务必向所有图层与统计函数传入完全相同的 `gap_chars`，确保各处空位口径严格统一。

## 利用 `information_content` 横向对比同一蛋白的不同结构域 {#ic-regions}

既然 `alignment_statistics()` 直接给出逐列的 `information_content`（比特），顺手比较催化口袋与无序尾区的平均信息量，就能把肉眼所见的“这里更保守”直接升级成可写入正文的扎实定量结论。

## 结合 logo 高度解读平票 `consensus`（`+`）列 {#tie-plus-logo}

每当 `geom_consensus()` 显示灰格 `+` 时，抬头扫一眼上方的 `geom_logo()` 就能立刻解惑：`E` 与 `D` 的对半分（同为酸性 `50/50` 对半分，很可能维持盐桥功能）与 `A` 对 `W` 的对半分（`50/50` 对比）在生化意义上天差地别！千万别不看具体配对字母就把 `+` 简单归为“无保守噪声”。

## 在副标题里顺手标明 logo 统计的序列数 `N` {#logo-n-subtitle}

在任何包含 `geom_logo()` 的成图副标题里顺手标注序列数 `N`（例如 `N = 8 paralogs, correction = TRUE`），能让读者第一时间客观掂量比特高度的统计稳健性。

## 在方法学段落完整交代熵与校正设置 {#report-entropy-methods}

每当论文发表保守度柱轨或序列标识时，请在方法学中简要写清三项设置：比对序列总数、是否开启 `correction = TRUE` 小样本校正，以及归一化究竟除以 `log2(4)`（核酸）还是 `log2(20)`（蛋白质）。这两句清晰说明即可确保同行评审完全可复现。
