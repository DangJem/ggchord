真实的蛋白质与核酸多序列比对通常以对齐后的 FASTA 文件存放在硬盘上，源自 MAFFT、MUSCLE、Clustal Omega 或 BioEdit。本节基于随包真实教学文件 **`inst/extdata/tutorial/protein-aligned.fasta`**，演示一条从读入、裁窗、去冗余命名到导出出版图的简洁可复现工作流。

## 从真实 `protein-aligned.fasta` 构建带保守柱与标识的网格图 {#from-fasta}

用 **`read_aligned_fasta(fa, alphabet = "AA")`** 读入比对文件，截取高度保守的催化组氨酸窗口（`cols 316–335`），将冗长 GenBank 标题精简为干净登录号（`AAK54648.1`、`Q9MBB1`、`AAK39113.1`…），计算逐列香农保守度，并依次叠加 `geom_grid()`、`geom_consensus()`、`layout_track("cons", side = "top")` 与 `geom_logo(method = "bits")`：

{{example:grid-from-fasta}}

三层纵向呼应一目了然：**`WIAHPG...DQVE`** 核心区稳居 `100%` 保守、上方 `bits` 字母高耸齐整；而第 `16`、`18`、`19` 列（`A/E/D`、`L/M`、`G/K`）柱高立刻下降并在 logo 中清晰叠出替换残基，进化保守与可变位点高下立判。

## 图层顺序技巧：保守柱贴紧矩阵、`geom_logo()` 居顶 {#track-logo-order}

留意 `grid-from-fasta.R` 里的图层添加顺序：先添加 **`layout_track("cons", side = "top")`** 再添加 **`geom_logo()`**，可以让紧凑的保守度柱条稳稳贴紧矩阵上沿，把高低起伏的序列标识留作最顶层皇冠；再加上一行 `theme(plot.title = element_text(margin = margin(b = 12)))`，主标题就不会贴撞最高的 `bits` 波峰。

## 投稿前的序列网格图五项核验清单 {#grid-checklist}

1. 保留原始比对 FASTA 只读不动，在 R 脚本内透明完成裁窗（`substr(...)`）与 ID 精简。
2. 只要做过窗口裁剪，就在标题或图注明确写出原始列区间（如 `cols 316–335`）。
3. 确认 `alphabet`（`"DNA"` / `"RNA"` / `"AA"`）准确，小样本（`N < 30`）`bits` 标识图建议标注是否开启 `correction = TRUE`。
4. 确认导出 PDF 中字符字号清晰不低于 `6 pt`，必要时用 `columns_per_line` 折行。
5. 终稿首选矢量 PDF/SVG，确保残基文字、空位短线与标识曲线在 `200%` 放大下依然锐利。

## `read_aligned_fasta()` 在读入阶段自动替你把好哪些关 {#read-aln-valid}

调用 **`read_aligned_fasta(fa, alphabet = "AA")`** 会在画下第一块残基之前自动执行三项守护校验：确保所有比对序列拥有**完全相同的列数**、按声明字母表（`"DNA"`、`"RNA"` 或 `"AA"`）核查字符合法性，并将原始序列与空位记录完整保留在 `$strings` 与 `$gaps` 中。在入口处就拦截截断行或非法字符，能省下大量下游排错时间。

## 安全精简冗长 GenBank 标题而不丢失可追溯来源 {#trim-headers}

从公共数据库导出的比对文件常带着诸如 `gi|14150838|gb|AAK54648.1|AF37` 的超长管道符标题，白白吃掉大半个左侧边距！像 `grid-from-fasta.R` 那样用 `sub(".*\\|([^|]+)\\|[^|]*$", "\\1", names(raw_aln$strings))` 提取精炼登录号（如 `AAK54648.1`、`Q9MBB1`、`AAK39113.1`），既让左侧行名干练清爽，又完全不篡改硬盘上的原始 FASTA，保留了百分之百的溯源依据。

## 决定用 `substr()` 裁窗还是用 `coord_grid(xlim = ...)` 放大 {#slice-vs-zoom}

制作紧凑独立的基序小图且已在标题注明原区间（如 `grid-from-fasta.R` 中的 `cols 316–335`）时，用 **`substr(raw_aln$strings, 316, 335)`** （局部 `1..20` 刻度）最简洁轻快；而当后续附表、结构映射或图注必须直接对照**原始全长列号（`316..335`）**时，请把全长比对传给 `coord_grid(xlim = c(315.5, 335.5))` 做无损放大！

## 只需四处修改即可把 `grid-from-fasta.R` 迁移到自有比对 {#adapt-msa}

想把这套工作流套用到自己的 MAFFT 或 MUSCLE 比对，只需调整四处：① 将 `fa` 指向自有 `.fasta` 路径；② 若为核酸比对，把 `alphabet = "AA"` 改为 `"DNA"` 或 `"RNA"`，并同步将保守度分母从 `log2(20)` 改为 `log2(4)`；③ 把 `scale_fill_residue("AA", palette = "clustalx_static")` 改为 `"nucleotide"` 或 `"purine_pyrimidine"`；④ 按目标列数微调 `columns_per_line` 与 `ggsave(width, height)`。

## 精简登录号后立即确认所有行名依然全局唯一 {#dup-header-check}

用正则截短标题时，偶尔会把同一基因的两个剪接异构体（如 `XP_001.1_isoA` 与 `XP_001.1_isoB`）误截成相同的短名！在精简标题后立刻补上一行 `stopifnot(!anyDuplicated(names(sub_seqs)))`，就能确保 `as_ggchord_alignment()` 绝不会因为重名发生意外冲突或报错——在分析高度近缘的旁系同源家族时尤为关键。

## 从 `20` 列入门窗口平稳进阶到 `60` 列 CHS 旗舰案例 {#scale-to-chs}

`grid-from-fasta.R` 与旗舰案例 `case-grid.R` 之间简直无缝衔接：两者读取**同一份随包 `protein-aligned.fasta`**，都用 **`alignment_statistics()`** 计算香农保守度并叠加 **`geom_consensus()`**、**`layout_track()`** 与 **`geom_logo(method = "bits")`**。进阶成旗舰图只需增加三步：把 `60` 列折成两个 `30` 列块（`columns_per_line = 30`）、在 `side = "bottom"` 挂上离散催化基序条，并换用柔和自定义生化色板。

## 在脚本头部记录多序列比对软件版本与关键参数 {#msa-provenance}

与点阵图工作流（`3.7.11`）一脉相承，`ggchord` 绘图时绝不暗中运行 MAFFT 或 Clustal。在 `read_aligned_fasta()` 上方简要写明所用比对软件、版本号、空位罚分与裁剪步骤，日后审稿人追问某个关键空位列如何推断时，整条证据链完整无缺。

## 先跑通随包 `protein-aligned.fasta` 模板再替换自有文件 {#verify-extdata}

在新项目里首次启用 `ggchord` 绘序列网格图时，先原样复制并跑通随包 `inst/extdata/tutorial/protein-aligned.fasta` 的 `grid-from-fasta.R` 模板！确认 `read_aligned_fasta()`、标题清洗、香农保守度、`geom_consensus()`、`layout_track()` 与 `geom_logo()` 全部在本地顺畅出图后，再替换为自己的 FASTA 文件，能把环境问题与数据格式问题彻底分开排查。

## 在导出网格图的同时顺手保存逐列统计附表 {#save-msa-stats}

`grid-from-fasta.R` 里驱动顶部 `Cons. (%)` 柱轨的 `stats` 对象本身就包含了 `n_total`、`n_nongap`、`occupancy`、`consensus`、`entropy` 与 `information_content`。顺手用 `write.csv(stats, ...)` 导出附表随 PDF 一并存档，审稿人即可核查每一根柱高背后的精确数值，省去二次重算。

## 合理抽选代表性序列行确保正式插图清爽可读 {#subset-rows}

虽然 `alignment_statistics()` 与 `geom_logo()` 轻松处理 `500` 条序列，但把 `500` 行全画进一张论文 PDF 只会让方砖小到看不见。更严谨优雅的做法是：**用全部 `500` 条序列计算保守柱**，用 `geom_grid()` 展示 `6–12` 条跨越各进化支的代表行，并在图注写明“logo 与保守度基于全量 `N = 500` 比对，矩阵展示 `10` 条代表序列”！

## 诚实处理部分测序片段首尾的延伸空位 {#terminal-gaps}

把较短的 Sanger 扩增子或残缺片段与全长基因对齐时，首尾大片短划线代表的是*尚未测到的末端*，并非真实的进化缺失！解读边缘空位前先核查 `margin = "row"` 占用率，如确需裁剪首尾未测区，请在 R 脚本内显式执行并记录窗口范围，绝不手工改动原始 FASTA。

## 用循环函数批量导出同一比对的多个保守结构域窗口 {#batch-domains}

大型多结构域酶常常在不同位置分布着三四个关键活性基序。把 `grid-from-fasta.R` 封装成一个小巧的 `plot_window(raw_aln, col_start, col_end, title)` 函数，五秒钟即可为每个基序批量生成风格统一的 `20–30` 列高清切片，极大提升整套补充材料的一致性。

## 对照 CHS 旗舰标准完成投稿前的最终复核 {#final-chs-qa}

在正式锁定任何一张序列网格图投稿前，花半分钟核完五条标准：① 行名精简且全局唯一；② 图注列区间与真实比对坐标分毫不差；③ `scale_fill_residue()` 配色与深色残基反差鲜明（推荐柔和自定色板或 `"clustalx_static"`）；④ 全部外挂轨带均有独立 `scale_for()` 作用域与清晰单位；⑤ 矢量 PDF 在期刊目标栏宽下锐利清晰且 `diagnose_ggchord()` 零问题。

## 将多结构域网格图脚本与只读比对文件规范分目录 {#script-folder}

把原始 `.fasta` 比对以只读方式存放在 `data/` 或 `examples/`，在 `scripts/` 中为每张正式图表保留一份简短 `.R` 脚本，成品 PDF/PNG 单独输出至结果目录，从源头上杜绝误改原始数据。

## 更新比对版本后快速重跑脚本排查列号漂移 {#msa-update-qc}

往 MAFFT 比对里哪怕只新加一条同源序列，也可能在上游引入新空位列并推动下游全体列号右移！每次更新比对后立即重跑 `alignment_statistics()` 与 `map_alignment_position()`，即可彻底杜绝注释静默偏移。

## 在发表档案中记录 `ggchord` 版本号确保多年后可复现 {#pkg-log-grid}

把 `sessionInfo()` 输出与终稿 PDF 一并归档，多年后课题组成员或审稿人回溯时都能确切复现所用 `ggchord` 版本每一处 logo 高度、残基配色与列号刻度。

## 随机抽检一列核验统计轨带与原始字符完全一致 {#verify-stats-raw}

读入 `read_aligned_fasta()` 后不妨随手抽查一列并用 `table(column_chars)` 与 `alignment_statistics()`保守列和一列含空位列，打印原始字符频数并与 `geom_logo()` 高度对照，做到心中有数、万无一失。

## 将探索草图与定稿出图脚本分开放置保持清爽 {#sep-scripts}

把临时探索代码与随论文归档的 `build-figure.R` 脚本分开维护，确保日后只需一条命令就能干净、确定地重建每一幅终稿图谱。
