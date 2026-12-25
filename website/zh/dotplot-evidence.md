原始 BLAST 或 PAF 比对结果往往在几条主干共线性对角线之外，夹杂着成百上千条极短、低一致性的噪声命中。绘图前，你既可以用熟悉的 **`dplyr::filter()`** 筛选，也可以直接调用专用的 **`filter_ggchord_links()`** 助手——同时务必把阈值写在脚本与图注里，避免读者把被过滤掉的空白区误判为毫无同源性。

## 用 `dplyr::filter()` 筛选并双通道映射相似度与跨度 {#after}

从三条跨度分别为 `21`、`6` 与 `12` 列的教学命中出发，执行 `dplyr::filter(hits, alignment_length >= 10)` 即可干脆地剔除 `6` 列短片段。在保留下来的两条 HSP（一致性分别为 `95%` 与 `75%`）上，于 `geom_dotplot_segment()` 中同时映射 **`colour = identity_pct`** 与 **`linewidth = alignment_length`**，一眼就能同时读出相似程度与比对长度：

{{example:dotplot-length-filter}}

把条件表达式直接写在 `dplyr::filter()` 里，任何熟悉 tidyverse 的读者都能一眼看懂筛选逻辑。只要需求是简单的一两条数值阈值，`dplyr::filter()` 就能让脚本保持简练、通透且易于在过滤前后核对 `nrow(hits)`。

## 使用专用 `filter_ggchord_links()` 执行多条件标准化筛选 {#helper}

当你需要在真实 BLAST 或 PAF 表上同时叠加多项生物学过滤条件时，**`filter_ggchord_links()`** 提供了一套紧凑且带校验的统一接口，涵盖 `min_identity_pct`、`max_identity_pct`、`min_length`、`max_evalue`、`min_bitscore`、`min_query_coverage`、`min_subject_coverage`、`keep_pairs`、`drop_self_links` 与 `sort_by`。调用 `filter_ggchord_links(raw_links, min_identity_pct = 90, min_length = 1500, drop_self_links = TRUE, sort_by = "alignment_length")` 后，`78` 条噬菌体 HSP 一举精炼为 `4` 条最强跨基因组锚点的前后对比：

{{example:dotplot-filter-helper}}

留意一个经 `R/` 源码核实的重要细节：`sort_by` 必须传入连线表中**真实存在的列名**（例如 `flagship_dotplot_example$links` 里的 `"alignment_length"` 或 `"identity_pct"`，而不是猜测的 `"length"`）。开启 `drop_self_links = TRUE` 还能一步剔除全部自比对主对角线，无需每次手写 `seq_id != seq_id2`。

## 对比连续与分箱模式下的 `scale_colour_identity_pct()` {#identity-scale}

在近缘噬菌体与细胞器比较中，大量 HSP 的一致性往往扎堆在 `80%` 至 `100%` 之间，普通的线性渐变色带很容易整片糊成相近的浅黄。`scale_colour_identity_pct()` 内置了贴合基因组学经验的分段刻度（`0, 50, 80, 90, 95, 100`）。下面并排对比 **`binned = FALSE`**（连续插值）与 **`binned = TRUE`**（离散阶梯分箱，利落拉开 `90–95%` 与 `95–100%`）：

{{example:dotplot-identity-scale}}

若希望同时传达匹配**质量**（颜色）与匹配**跨度**（粗细），可搭配 `scale_linewidth_continuous(name = "Span (kb)", range = c(0.4, 1.8))`。在密集矩阵中务必把线宽上限控制在克制的 `<= 2.0` 左右，防止粗大的高一致性主线遮盖紧邻的微小倒位。

## 坚持每条观测 HSP 独立占一行 {#summaries}

切忌把合并或聚合后的区间当作单条连续比对喂给 `geom_dotplot_segment()`。`bundle_ggchord_links()` 与 `stat_link_bundle()` 是为宽幅连带概览（`3.2`–`3.5`）设计的，用来收拢密集弧带以减少视觉混乱；而在点阵图里强行合并相邻两条 HSP 会抹掉两者之间真实的插入缺失空隙——因此请始终保证 `geom_dotplot_segment()` **一条观测 HSP 一行**、`geom_dotplot_point()` **一对观测坐标一行**。

## 透明记录过滤前后的比对行数 {#audit-filter}

每当加上 `filter_ggchord_links()` 后某条预期对角线突然消失，不妨在过滤前后分别跑一行 `dplyr::count(seq_id, seq_id2)` 对照行数。当你亲眼看到 `(MT108731.1, OQ646790.1)` 在 `min_identity_pct = 90` 下从 `14` 条降到 `0` 条时，就能立刻确定是阈值生效而非 `seq_id` 拼写错误导致了空格。顺手把筛选后保留的条目数写进图标题（如 `n = 4`），审稿人一眼便知过滤力度。

## 过滤条件与相似度标度的常见排查 {#evidence-troubleshoot}

- **报错 `filter_ggchord_links(): sort_by column not found`：** 传入表里实际存在的列名（如 `"alignment_length"`、`"identity_pct"` 或 `"bitscore"`）。
- **图例颜色全部压在最底端：** 检查 `identity_pct` 是 `0..100` 百分比还是 `0..1` 小数；`scale_colour_identity_pct()` 默认范围是 `limits = c(0, 100)`。
- **短促高一致性片段被旁边粗线压住：** 绘图前按长度降序或重要性排序，并克制设置 `linewidth` 上限。
- **混用 PAF 与 BLAST 表后大量行消失：** 当 PAF 表缺少 `evalue` 列或含 `NA` 时，指定 `max_evalue` 会过滤掉缺失行；合并 `read_blast()` 与 `read_paf()` 表时应先核对列完整性。

## 何时用淡色分层而非直接删掉弱命中 {#soft-fade}

在探索分析阶段，建议先用低透明度（`alpha = 0.25–0.35`）把较弱命中淡淡铺在底层，高亮主干锚点，再决定是否硬性截断。硬过滤更适合最终汇总成图以消除干扰——前提是你已经核查过弱背景里并未藏着真正有意义的远缘旁系同源或古老重复。

## `filter_ggchord_links()` 全参数速查表 {#filter-ref}

经直接核对 `man/filter_ggchord_links.Rd`，所有筛选条件均为可选且默认 `NULL`（`drop_self_links` 默认 `FALSE`），只需按需开启：`seq_ids` 仅保留指定参考序列相关的比对；`min_identity_pct` 与 `max_identity_pct` 限定百分比一致性范围（`0..100`）；`min_length` 过滤过短噪声片段；`max_evalue` 与 `min_bitscore` 把控统计显著性；`min_query_coverage` 与 `min_subject_coverage` 按覆盖度比例筛选；`keep_pairs` 精确保留指定的 `(seq_id, seq_id2)` 序列对；`drop_self_links = TRUE` 一键剔除主对角自比对；`sort_by` 则按表中真实存在的数值列排序。

## 线段在断点交叉时为什么绘制先后顺序至关重要 {#draw-order}

在 ggplot2 与 `ggchord` 的绘制机制中，数据表里排在*越靠后*的行会覆盖在*越靠前*的行之上。如果一条冗长却只有 `72%` 一致性的古老弱匹配排在 `99%` 主干锚点后面，它就会压在亮黄主线上破坏对比度！绘图前养成按 `identity_pct` 升序排列（`sort_by = "identity_pct"` 或 `arrange(identity_pct)`）再传给 `geom_dotplot_segment()`，确保高一致性主干永远干净地浮在最表层。

## 让 `identity_pct` 色阶兼顾高区分度与色盲友好 {#cb-identity}

内置的 `scale_colour_identity_pct()` 采用借鉴 viridis 思想的感知均匀渐变（深蓝 → 青绿 → 嫩绿 → 亮黄），并锁定 `0, 50, 80, 90, 95, 100` 关键阈值。由于明度随一致性单调上升，它在色盲视角与黑白印刷稿中都能保持良好层次——远胜于容易把 `75%` 绿与 `90%` 黄混淆的彩虹色阶。当论文结论需要明确区分 `>= 95%`（种级保守）与 `80–90%`（属级相似）等硬门槛时，优先开启 `binned = TRUE`。

## 克制映射 `linewidth`，避免把短小缺口画成“实心墙” {#linewidth-honesty}

请牢记 `linewidth` 按设备物理毫米渲染，并不会随碱基缩放比例自动变细！在 `50 kb` 噬菌体矩阵里，一条 `2.5 mm` 宽的粗线在纸面上能盖住几百个碱基，很容易把真实的 `150 bp` 缺失小缝彻底糊平，造成两条独立 HSP 首尾相连的假象。多基因组密集矩阵建议将 `range = c(0.35, 1.5)`，只有间隙开阔的双序列教学图才适合使用更粗的线宽（`1.2–2.2`）。

## 在脚本中灵活搭配 `dplyr::filter()` 与 `filter_ggchord_links()` {#dplyr-vs-helper}

需要定制化逻辑时（例如按 `source_hsp_id` 正则筛选、基于派生跨度比值过滤，或为 `facet_wrap()` 构造自定义层级标签），直接使用 **`dplyr::filter()`** 最为灵活直观；需要标准化的比对质量过滤（`min_identity_pct`、`min_length`、`max_evalue`、`drop_self_links`）时，调用 **`filter_ggchord_links()`** 则更紧凑、带输入校验，能减少手写条件出错。

## 使用 `keep_pairs` 精准锁定关注的序列对子集 {#keep-pairs}

在包含 `10` 条基因组的全比较（共 `100` 个有序单元格）里，全盘铺开往往会淹没正文真正讨论的那几对重点关系。借助 `filter_ggchord_links()` 的 `keep_pairs` 参数，可以精准保留目标有序 `(seq_id, seq_id2)` 组合，完整留存所有相似度、链向与原始元数据列，同时绝不污染归档的全量比对表。

## 区分覆盖度比例筛选与绝对长度筛选的适用场景 {#coverage-vs-len}

同样一段 `1,000 bp` 的 HSP，在 `50 kb` 噬菌体基因组里只占 `2%`，但在 `2 kb` 质粒里却高达 `50%`！这正是 `filter_ggchord_links()` 同时提供绝对值 **`min_length`**（适合统一剔除短随机噪声）与相对比例 **`min_query_coverage` / `min_subject_coverage`**（适合确保小型质粒或病毒片段具有足够全长覆盖）的原因。选用哪一类门槛，都应在图注里明明白白交代清楚。

## 避免近缘群体在默认色阶下大片泛黄饱和 {#sat-cohort}

当一次院内暴发追踪中的所有分离株核苷酸一致性都高达 `99.5%` 至 `100%` 时，默认 `limits = c(0, 100)` 会把所有线段都染成一模一样的亮黄色。此时可显式传入收窄范围（例如 `scale_colour_identity_pct(limits = c(95, 100), breaks = c(95, 97, 98, 99, 100))`）重新拉开层次——但务必让图例刻度醒目清晰，避免读者把 `96%` 误当成 `50%`。

## 完整保留过滤剔除行数以经受同行评议核查 {#dropped-counts}

发表经过筛选的点阵图时，顺手在分析日志里打印一行简短记录（如 `retained = 4 / 78 HSPs`）会带来极大便利。审稿人常常会追问“换更严的 E 值阈值时这个重排是否还在”或“放宽相似度会不会出现更多旁系同源”——保留原始表与过滤表双对象，几秒钟就能准确作答。
