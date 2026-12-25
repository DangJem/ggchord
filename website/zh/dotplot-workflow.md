真实的比较基因组学分析很少从手敲的玩具 `data.frame()` 开始。本节带你完整走通从原始文件到成图的可复现工作流：直接用 `read_blast()` 导入随包真实 BLAST TSV 结果、用 `facet_wrap()` 按一致性分层拆面，并明确什么时候应该从 `coord_dotplot()` 切换到 `coord_collinear()` 或 `coord_grid()`。

## 用 `read_blast()` 直接读入真实 BLAST TSV 文件 {#from-files}

对随包真实噬菌体比对文件 `extdata/tutorial/MT108731.1__MT118296.1.tsv` 直接调用 **`read_blast()`**——它会自动解析原始 BLAST 列、规范化保存升序区间（`start <= end`、`start2 <= end2`）并提取 `strand` 与 `strand2`，无需手工翻折坐标即可无缝接入 `geom_dotplot_segment()`：

{{example:dotplot-from-files}}

细看这张单对真实比对图：一条醒目的亮黄高一致性主对角线把 `MT108731.1` 的 `20,000–52,000 bp` 精准对齐到 `MT118296.1` 的几乎全长（`1–32,090 bp`），同时清楚保留了 `20–27 kb` 附近的细微缺口。图上每一个端点都严格可溯源至硬盘上的原始 TSV 文件。

## 用 `facet_wrap()` 按一致性分层对比主干与远缘匹配 {#facets}

与其让微弱的跨进化支同源片段淹没在亮黄色的 `95–100%` 主对角线底下，不如先给每行标上一个简洁的 `tier` 分层（`Identity >= 90%` 对 `Identity < 90%`），再直接加上 **`facet_wrap(~tier, ncol = 2)`**。左右两面板共享完全相同的 `4 × 4` 矩阵坐标，一眼就能对比近缘核心共线性（左）与古老分化片段（右）：

{{example:dotplot-facets}}

只要两张视图共享相同的 `seq_id` 顺序与间隙设置，分面就远比手动用 `patchwork` 拼装干净——一个 ggplot 对象、一套同步标度、一张统一图例！

## 适配 `coord_dotplot()` 工作流的常见比对读入器 {#readers}

| 输入文件格式 | `ggchord` 读入函数 | 规范化核心输出 |
| --- | --- | --- |
| BLAST 表格（`outfmt 6` / `7`） | `read_blast(file)` | `seq_id`、`start`、`end`、`seq_id2`、`start2`、`end2`、`strand`、`strand2`、`identity_pct`、`alignment_length` |
| minimap2 PAF | `read_paf(file)` | 规范升序区间、相对方向与比对质量 |
| MUMmer delta | `read_mummer()` | 参考与查询比对块 |
| 原始未比对 FASTA | `read_fasta_lengths(..., keep_sequence = TRUE)` | `seq_id`、`length`、`sequence`，直通 `find_kmer_matches()` |
| 带空位比对 FASTA | `read_aligned_fasta(file, alphabet = "DNA")` | `$strings` 字符向量（先去空位再送入 `find_kmer_matches()`） |

## 何时用 `coord_dotplot()`、`coord_collinear()` 或 `coord_grid()` {#choose-view}

面对**全对全矩阵比较**、**单序列内部重复/倒位排查**或**多处重排的 k-mer 差异探索**时，首选 **`coord_dotplot()`**；当你希望把 `3–6` 个共线性位点的基因箭头、外显子结构与宽幅连带串联成叙事主线时，切换到 **`coord_collinear()`**（`3.3`）；当你真正需要逐字审查**单个碱基、氨基酸或错配位点**时，再下钻到 **`coord_grid()`**（`3.8`）。

## 投稿前的点阵图可复现核验清单 {#workflow-checklist}

1. 将原始 `.tsv`、`.paf`、`.fna` 与 `.fasta` 原封不动归档，把全部过滤（`dplyr::filter()` / `filter_ggchord_links()`）明文写在脚本中。
2. 在图注里完整写明 `k`、`strand`、`min_identity_pct`、`min_length` 与 `drop_self_links`。
3. 确认 `x_gap`、`y_gap`、`x_group_gap` 与 `y_group_gap` 全部使用源坐标单位（`bp` / `aa`）。
4. 核对 `ratio`（优先 `ratio = 1`），并在最终导出物理尺寸下确认 `diagnose_ggchord()` 返回 `issues: 0`。
5. 同步保存 `sessionInfo()` 与终稿 PDF/PNG，方便审稿返修时秒级复现。

## 真实文件点阵图流程常见报错排查 {#workflow-troubleshoot}

- **读入 BLAST 后图上空无一物：** 核对 `read_fasta_lengths()` 中的 `seq_id` 是否与 BLAST TSV 里的登录号逐字一致（去除 FASTA 标题首个空格后的描述文本）。
- **分面中出现空白面板：** 调用 `facet_wrap(~tier)` 前确认 `tier` 两类取值各含至少一行。
- **怀疑比对长度相差 1 bp：** `ggchord` 严格采用与 BLAST 原生一致的 **1-based 闭区间升序坐标**（`1..L`），无需手动减 1。
- **PAF 与 FASTA 的序列名不一致：** 检查 `read_paf()` 返回列名并确认 `length` 等于真实分子长度，以免片段越过 `bounds`。

## `read_blast()` 为点阵图自动规范化了哪些关键列 {#read-blast-details}

原始 BLAST 表格（`outfmt 6`）在遇到负链目标命中时，会直接写出 `sstart > send`——普通绘图脚本极易因此出错。调用 **`read_blast()`** 可以透明读取 `outfmt 6` 与带注释的 `outfmt 7` 文件，在 `source_start` / `source_end` / `source_start2` / `source_end2` 中完整保留原始证据供随时审计，同时自动规范化为升序闭区间 `start <= end`、`start2 <= end2` 并提取明确的 `strand` 与 `strand2`，开箱即可接入 `geom_dotplot_segment()`。

## 使用 `read_paf()` 顺畅导入 minimap2 全基因组比对 {#read-paf-details}

在长读长组装与大型细菌染色体比对中，minimap2 生成的 `.paf` 文件可以通过 **`read_paf()`** 直接读入为完全相同的规范连线契约。需要留意的是：PAF 原生采用零基半开区间，`read_paf()` 会在读入阶段准确转换为 `ggchord` 统一的一基闭区间升序整数（`1..L`），确保它与 FASTA 坐标和 GFF3 注释无缝对齐、绝不差一。

## 在真实工作流里融合 `read_blast()` 与 `find_kmer_matches()` {#hybrid-workflow}

最具信息密度的比较基因组工作流，是把精确词种子与统计局部比对融进同一个可复现脚本：先用 `read_fasta_lengths(..., keep_sequence = TRUE)` 读入原始 FASTA，再用 `find_kmer_matches(seqs, k = 15, strand = "both")` 计算背景词匹配（大基因组改用分箱聚合），接着用 `read_blast()` 读入显著 HSP 并由 `filter_ggchord_links()` 滤除噪声，最后把淡色散点铺在彩色 HSP 线段之下。

## 为什么共享坐标轴时 `facet_wrap(~tier)` 优于手动拼图 {#facet-vs-stitch}

在 `dotplot-facets.R` 中，把 `Identity >= 90%` 与 `Identity < 90%` 拆成并排对照只需短短**一行代码**（`facet_wrap(~tier, ncol = 2)`），而不必复制两遍完整的 `ggchord()` 管道。左右两面板自动共享完全一致的 `x_order`、`y_order`、`x_gap`、`y_gap`、`ratio = 1` 与唯一的 `Identity (%)` 图例，彻底消除后期返修时两幅图参数意外跑偏的风险。

## 维护不可变的 `data-raw/` 原始目录与可追溯归档 {#provenance-workflow}

绝对不要在电子表格软件里手工修改下载来的 `.tsv`、`.paf` 或 `.fna` 文件去截短序列名或删掉弱命中。请保持原始输入只读不动，把 `sub(...)` 或 `mutate(...)` ID 清洗、链向核对与阈值过滤全部明文写在 R 脚本中，并在终稿导出前按目标 PDF 尺寸跑一遍 `diagnose_ggchord()`。日后一旦课题组新增第五条噬菌体基因组，重跑同一脚本即可确定性更新整套矩阵与图注。

## 顺手导出一张与点阵图逐条对应的 HSP 汇总附表 {#companion-table}

阅读复杂比对点阵图的审稿人，常常会要求提供最长的那几条对角线对应的精确坐标与 E 值。由于你传给图层的 `kept` 对象本身就是一个已经升序规范化、审计完毕的 tibble，只需用 `write.csv(kept, ...)` 或导出干净 TSV 附表，就能保证表格里的每一行与图上的每一条线段一一严格对应。

## 从点阵图宏观发现迈向 `3.8` 序列网格逐字核验 {#bridge-to-grid}

当 `read_blast()` 与 `coord_dotplot()` 帮你在 `20,000–20,060` 碱基附近锁定了一个引人关注的倒位断裂点或高分化缺口后，只需带着完全相同的 `seq_id` 与源坐标平滑切入 `coord_grid()`（`3.8`）。“宏观全矩阵点阵（`3.7`）→ 局部基因共线性（`3.3`）→ 单碱基/氨基酸网格（`3.8`）”这条三级递进路线，正构成了 `ggchord` 最完整的比较基因组叙事闭环。

## 读入 `read_blast()` 后立即做三项极简健康检查 {#blast-cols-check}

每次运行完 `links <- read_blast(blast_file)`，先花一秒钟做三项极简健康检查：确认 `nrow(links) > 0`、确认 `all(links$start <= links$end & links$start2 <= links$end2)`（验证升序规范区间）、并查看 `range(links$identity_pct)`（确认是 `0..100` 百分比而非 `0..1` 小数）。这三步足以把九成莫名其妙的空白图问题拦在绘图之前。

## 确保不同读入器输出的 `seq_id` 命名完全统一 {#reader-ids}

不同生信工具处理序列标题的方式各不相同：FASTA 可能写着 `>MT108731.1 Escherichia phage`，BLAST 只取首个空格前的 `MT108731.1`，而 GFF3 的版本号后缀有时也不统一。最好在导入后第一时间用一致的清洗规则统一 `seq_id`，确保 `read_fasta_lengths()`、`read_blast()`、`read_paf()` 与 `read_gff()` 全部基于同一套精确键名对接。

## 在脚本头部记录外部比对软件版本与核心命令 {#aligner-provenance}

正因为 `ggchord` 严格遵循“绘图不暗中运行比对”的原则，建议在 `read_blast()` 上方的脚本头部简短记录生成该 TSV/PAF 文件所用的 `blastn` 或 `minimap2` 命令行与版本号。半年后回溯项目或回复审稿人质询时，整条从原始序列到最终图谱的证据链都能完整闭环。

## 只需五处替换即可将 `dotplot-from-files.R` 用于自有数据 {#adapt-five-lines}

想把随包噬菌体演示快速换成自己的双序列比对，只需改动五处：将 `blast_file` 换成你的 `outfmt 6`/`7` TSV 路径、用 `read_fasta_lengths()` 生成两行 `seqs` 表、把 `x_order` 与 `y_order` 改成你的两条登录号、必要时加上 `filter_ggchord_links()` 降噪，并按序列长度微调 `ggsave(width, height)`。其余所有细节——升序坐标规范、链向斜率、阶梯相似度配色与 `ratio = 1`——全部开箱即用。

## 定稿前的点阵图五秒终检 {#final-dotplot-qa}

把任意一张点阵图插进论文正稿前，按顺序花五秒钟核完五条：横纵两轴单位与刻度方向（`1 → L`）清晰可见；`ratio` 保持为 `1`（若改过比例则图注已明确说明）；空白格已核实不是漏跑比对或过滤过严；所有间隙参数（`x_gap`、`x_group_gap`）均为真实源坐标单位；且 `diagnose_ggchord()` 在最终物理导出尺寸下返回零问题。
