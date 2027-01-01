早在运行 BLAST 或 MUMmer 之前，直接从原始序列字符串里扫描精确的 `k` 字母词匹配，就能以几乎零成本、无额外假设的方式快速看清两条序列之间的同源主干、重复区与局部差异。在 `ggchord` 中，**`find_kmer_matches()`** 会将全部精确种子坐标输出为规范 tibble，无需任何外部命令行软件即可直接喂给 `geom_dotplot_point()`。

## `find_kmer_matches()` 精确签名与返回列名 {#signature}

经直接核对 `man/find_kmer_matches.Rd`，该函数的完整签名为 `find_kmer_matches(query, subject = NULL, k, alphabet = "DNA", strand = "auto", max_matches = 5e+06)`。省略 `subject = NULL` 时，函数会在 `query` 内部执行全对全比较。特别要记住一个关键列名：**返回表用来标记正反向极性的列叫 `direction`（取值 `"+"` 或 `"-"`），而不是 `strand`**，其余列分别为 `seq_id`、`pos`、`seq_id2`、`pos2`、`k` 与 `word`：

| 参数或返回列 | 含义与使用规则 |
| --- | --- |
| `query`、`subject` | 含 `seq_id`、`length`、`sequence` 的序列表（或命名字符串向量） |
| `k` | 精确匹配词长；增大 `k` 可指数级压低随机背景噪声 |
| `alphabet` | 字母表，支持 `"DNA"`（默认）、RNA 或蛋白质（`"AA"`） |
| `strand` | 扫描方向：`"forward"`、`"both"` 或 `"auto"`（DNA 自动检查双链） |
| `max_matches` | 安全上限（`5e+06`），防止过小 `k` 引发内存爆炸 |
| 返回列 `direction` | 正向命中记为 `"+"`，反向互补命中记为 `"-"` |

## 在真实叶绿体 DNA 上直观对比 `k = 5`、`k = 9` 与 `k = 15` {#k-sweep}

观察 `k` 如何显著改变随包两段真实 *Opuntia* 叶绿体序列（`AF191659.1` 对 `AF191658.1`，经 `read_aligned_fasta(fa, alphabet = "DNA")` 读入并去除空位）：`k = 5` 时共命中 `3,572` 次，随机背景点几乎铺满整个方框；升至 `k = 9` 时，背景瞬间坍缩成寥寥数点（`934` 次），同时清晰暴露了 `600 bp` 附近的微小缺口；再到 `k = 15` 时，`861` 次命中直接刻出一条纤尘不染的主对角线：

{{example:dotplot-kmer-compare}}

留意一个经 `R/` 源码实测的读入细节：**`read_fasta_lengths()` 会明确拒绝带空位的比对 FASTA**，并提示改用 `read_aligned_fasta(file, alphabet = "DNA")`。将 `aln$strings` 用 `gsub("-", "", ...)` 去掉空位即可恢复真实的未比对分子长度（`894 bp` 与 `896 bp`），保证横纵坐标与原始 GenBank 记录分毫不差。

## 开启 `strand = "both"` 捕获反向倒位模块 {#strand-modes}

当两条序列共享一段反向互补的 `32 bp` 基序时，如果停留在 `strand = "forward"`，整条倒位模块都会悄无声息地漏掉——左图里只剩下两个毫无意义的随机 `7`-mer 杂点！只要切换为 **`strand = "both"`** 并用 `aes(colour = direction)` 上色，右图立刻把 `26` 个反向互补词命中完整还原成一条鲜明的**右下倾斜副对角线**：

{{example:dotplot-strand-modes}}

两色对比一目了然：蓝灰上升线确认正向保守（`direction == "+"`），赤陶橙下降线确认反向互补保守（`direction == "-"`）。在 DNA 点阵图里，未确认启用 `strand = "both"`（或确认 `strand = "auto"` 已扫描双链）之前，切勿贸然把某段区域断言为“缺失”。

## 跨尺度选择词长 `k` 的实战指南 {#choosing-k}

| 序列规模与分化程度 | 推荐 `k` 值 | 选型依据 |
| --- | --- | --- |
| 短小或高分化基因/基序（`< 2 kb`） | `5`–`8` | 保住短小保守岛，同时在噪声淹没前仍可辨认主干 |
| 质粒与细胞器基因组（`2–20 kb`） | `9`–`15` | 耗时 `< 1 s` 即可绘出锐利对角线，几乎没有偶然噪点 |
| 近缘噬菌体（`30–100 kb`） | `15`–`21` | 直接凸显共线性主干；若做二维分箱密度图，调小 `k`，也可降到 `9`–`11` |
| 大型细菌基因组（`> 1 Mb`） | `21`–`31` | 确保命中总数远低于 `max_matches` 安全上限，聚焦核心骨架 |

## 理解 `k` 值背后抑制随机噪声的简单概率 {#k-math}

在 `A/C/G/T` 比例均衡的随机 DNA 序列里，任意一个 `k`-mer 平均每 `4^k` 个位点才会靠巧合撞上一次。把 `k` 从 `5`（约 `1 / 1,024`）提高到 `9`（约 `1 / 262,144`），随机背景命中数会陡降 `256` 倍——这正是上方 *Opuntia* 图中仅增加四个碱基就扫清满屏雪花噪点的数学原因！反过来也要注意敏感度权衡：只要比对中出现 **1 个 SNP**，就会同时打断相邻的 **`k` 个重叠 `k`-mer**，在对角线上刻出一个长约 `k` 个碱基的小缺口（在上方 `k = 15` 图 `600 bp` 附近就能肉眼看到这处缺口）。

## 用 `alphabet = "AA"` 扫描蛋白质氨基酸序列 {#protein-kmer}

因为蛋白质使用 `20` 种氨基酸字母表而非 `4` 种碱基，偶然碰撞的概率下降得快得多：哪怕只取 **`k = 3` 或 `k = 4`**（随机概率约 `1 / 8,000` 至 `1 / 160,000`），也能画出非常锐利的蛋白点阵图！在 `find_kmer_matches()` 中显式传入 `alphabet = "AA"`——蛋白序列没有反向互补链，故 `strand` 自动仅沿正向比较，因此只沿正向比较。

## 妥善应对 `max_matches` 上限与低复杂度重复 {#max-matches}

多聚腺苷酸尾、微卫星与高重复串联阵列在 `find_kmer_matches()` 中会呈平方级爆炸：一段短短 `2 kb` 的同聚物就能在毫秒间生成数百万对冗余命中。内置的 `max_matches = 5e+06` 上限会在卡死 R 会话之前果断报错拦下失控计算。一旦遇到上限报警，请优先增大 `k`、在上游软屏蔽低复杂度简单重复，或改用 **二维分箱聚合**（`count(qbin, sbin)`）——旗舰图 `case-dotplot.R` 正是靠它轻松驾驭了近百万个 `9`-mer 命中。

## 为什么 k-mer 种子与局部 HSP 互补而非互相替代 {#kmer-vs-hsp}

精确 k-mer 捕捉的是*无空位罚分、无 E 值截断的严格一致词*——最擅长揪出被启发式比对器悄悄丢弃的短回文、低复杂度岛与微弱重复；而 BLAST 或 PAF 输出的 HSP 则把错配与小缺口缝合成带统计显著性与百分比一致性的完整区间。把淡色的 `geom_dotplot_point()` 铺在底层、把醒目的 `geom_dotplot_segment()` 叠在表层，即可在一幅图里兼收两家之长。

## `find_kmer_matches()` 常见报错与排查 {#kmer-troubleshoot}

- **在 `geom_dotplot_point()` 中报错 `object 'strand' not found`：** 映射列请写 `aes(colour = direction)`，**不要**写 `strand`——`find_kmer_matches()` 的返回列名是 `direction`（`"+"` / `"-"`）。
- **报错 `use read_aligned_fasta() for gapped input`：** 带空位的比对文件请改用 `read_aligned_fasta(fa, alphabet = "DNA")` 读入并先剔除 `"-"`。
- **意外返回零行：** 核对序列字母大小写与 `length`、`nchar(sequence)` 是否一致，并尝试调小 `k` 或开启 `strand = "both"`。
- **数十万散点渲染缓慢：** 先按 `150 bp` 或 `1 kb` 做二维分箱再用 `geom_tile()` 或 `geom_point()` 绘制，或把 `k` 提高 `2–4` 个碱基。

## 正确区分带空位与无空位 FASTA 的读入方式 {#fasta-loading}

日常拿到的 FASTA 文件分为两类：**原始未比对序列**（如 `pUC19.fna`）与**包含 `"-"` 空位的多序列比对文件**（如 `opuntia-aligned.fasta`）。前者直接交给 `read_fasta_lengths(file, alphabet = "DNA", keep_sequence = TRUE)`；后者会被 `ggchord` 的 `read_fasta_lengths()` 主动拦截并提示改用 `read_aligned_fasta(file, alphabet = "DNA")`（蛋白用 `"AA"`）。将返回的 `$strings` 去掉 `"-"` 后，即可得到完全真实的未比对坐标并安全送入 `find_kmer_matches()`。

## 从精确 k-mer 对角线读出 SNP 缺口与微重复 {#snp-gaps}

与会自动跨过少量错配的带空位 BLAST 不同，精确 `k`-mer 点阵图如同一把毫不留情的点突变放大镜。当一条用 `k = 15` 画出的主对角线突然出现微小空白断口、随后又沿着*完全相同的 `45°` 延长线*无缝接上时，你抓到的是一个**点突变（SNP）**，而不是缺失！只有当续接的线段相对原延长线发生垂直或水平错位时，才说明发生了真实的碱基插入或缺失。

## 核对 `direction = "+"` 与 `"-"` 同物理坐标的对应关系 {#kmer-direction-coords}

在 `find_kmer_matches()` 返回的数据框中，每一行都记录了共享 `k`-mer 词在`query` 序列上的起点 `pos` 与 `subject` 序列上的起点 `pos2`。当 `direction == "+"` 时，`pos` 每增加 `+1`，`pos2` 也增加 `+1`，串联出标准 `45°` 上升点列；当 `direction == "-"` 时，`pos` 每增加 `+1`，`pos2` 沿反向互补链移动 `-1`，串联出标准 `-45°` 下降点列——与 `geom_dotplot_segment()` 的斜率语义完全统一。

## 在大规模比较中按对角簇过滤孤立随机 k-mer 杂点 {#filter-kmer-noise}

即便取了适中的 `k` 值，大型基因组之间仍可能散落着零星偶然撞车的孤点。真实同源区域必然会在几乎恒定的对角偏移量上聚集成簇（正向看 `pos2 - pos`，反向看 `pos2 + pos`）。只需简洁的两行 `dplyr`（先执行 `mutate(diag = ifelse(direction == "+", pos2 - pos, pos2 + pos))`，再接 `add_count(seq_id, seq_id2, direction, diag) |> filter(n >= 5)`），就能彻底扫除随机噪点，同时完整保住每一段真正的保守模块。

## 真实序列中含 `N` 简并碱基时的处理原则 {#ambiguous-n}

真实组装染色体或测序序列往往包含标示缺口的 `N` 字符。由于 `find_kmer_matches()` 严格在有效字母表上做精确匹配，含 `N` 窗口会诚实地断开对角线，而不会在未知序列上捏造假匹配。请在原始 FASTA 中保留 `N` 缺口，确保读者能够清楚区分“已测出无同源”与“尚未测序”。

## 在放大到兆碱基规模前先评估 `k`-mer 运行成本 {#kmer-perf}

在质粒与 `50–80 kb` 噬菌体上，`find_kmer_matches()` 即使取 `k = 9` 或 `k = 11` 也只需零点几秒就能轻松跑完。但在迈向数兆碱基的细菌染色体之前，最好先用保守的 `k = 21` 或 `k = 25` 做一次单对试跑并查看 `nrow(hits)`，再按需逐步调小 `k`，这样能避免在探索阶段突然撞上 `max_matches` 安全上限。

## 为精确 `k`-mer 选择克制的 `geom_dotplot_point()` 样式 {#kmer-styling}

精确词匹配在序列上往往是逐碱基紧挨着的（`1, 2, 3, ...`）。如果选用过大的实心圆点（`size = 2, alpha = 1`），原本纤细的对角线会膨胀成粗条，反而遮没了旁边真实的单碱基缺口。清爽双序列图建议用 `size = 0.4–0.9`、`alpha = 0.5–0.75`；若铺在彩色 HSP 底层做纹理衬托，则将 `k`-mer 散点压低到 `size = 0.35, alpha = 0.25–0.35`。
