多基因组 BLAST 或 PAF 比对动辄产生数十乃至上百条局部匹配。直接将原始记录全部画到堆叠行间，会把走廊糊成一片不透明的网，宏观共线性荡然无存。

`ggchord` 提供了一套全程可追溯的四步高密治理工具：**自动减交叉排布**、**显式筛选与去重**、**统计聚合与热点密度层**，以及**支系分组同行排布与括号标注**。

## 用 `suggest_sequence_layout()` 自动减交叉 {#auto-order}

在删减任何一条比对之前，先检查乱麻是否只是行序或方向不合适造成的。**`suggest_sequence_layout(seqs, hits)`** 会依据比对权重（默认 `weight = "aligned_length"`）返回推荐的 `order` 与 `orientation`（`1` / `-1`）向量，直接传给 `layout_sequences()` 即可：

{{example:collinear-auto-order-compare}}

对照两幅图：**右图**中 `suggest_sequence_layout()` 瞬间将四条噬菌体的同源区块拉成清爽的竖向对齐走廊，大幅减少交叉。若论文以某条参考基因组为中心，传入 `reference = "MT108731.1"` 即可锁定其正向方向。

## 显式筛选与去重并注明保留条数 {#filtering}

当短小噪声命中依然遮挡主共线区块时，调用 **`filter_ggchord_links()`** 明确设定门槛，并用 **`deduplicate_ggchord_links()`** 去除冗余记录——同时把所用阈值（`min_length`、`min_identity_pct`）与保留行数直接写进标题或图注：

{{example:collinear-filter-dedup}}

与随意手工删行不同，`filter_ggchord_links()` 完整保留规范的 `ggchord_link_df` 元数据与来源证据追踪，让每一步精简都经得起核查。

## 用 `stat_link_bundle()` 与 `stat_link_density()` 聚合高密匹配 {#bundling}

如果想保留*全部*原始比对信息而不画成百上千条重叠多边形，可直接在未改动的 `hits` 表上叠加以下一层或两层统计几何：

- **`stat_link_bundle(bins = 12, min_bundle = 2)`**：将邻近共线命中汇总成宏观走廊，暴露 **`after_stat(n_members)`** 用于编码命中条数。
- **`stat_link_density(bins = 24, normalization = "pair_max")`**：暴露 **`after_stat(density)`** 突出局部热点，并按每对序列各自峰值箱归一化，使弱相似对的热点同样可见。

{{example:collinear-bundle-density}}

## 用 `seq_groups()` 按支系同行排布并加右侧括号标签 {#groups}

在 `coord_collinear()` 中，**`seq_groups(by = "clade", order = c("Clade A", "Clade B"))`** 会把属于同一支系的序列**并排放在同一水平行上**（以 `gap` 分隔），同时用 **`group_gap`** 拉开不同支系行之间的垂直距离。搭配 **`geom_seq_group_label(bracket = TRUE, side = "right")`**（留意内部的 `label_layout = label_layout_fixed(side = "positive", offset = 8)` 使用规范法向方向！）即可完成清晰分组：

{{example:collinear-groups-brackets}}

仔细阅读图中层级结构：

- **`Clade A`** 将 `A1` 与 `A2` 并排置于顶行，中间留出 `gap = 12 mm`。
- **`Clade B`** 将 `B1` 与 `B2` 并排置于底行，两行之间由 `group_gap = 22 mm` 拉开走廊。
- **零虚假 `geom_seq_break()` 断口：** 四条序列均诚实展示完整 `1..L` 全长，支系区隔完全由分组布局表达。

## 自动减交叉、显式筛选与支系分组的五条实操细节 {#density-details}

1. **解读 `suggest_sequence_layout()` 返回值并锁定主参考：** 返回列表包含推荐的 `order`（seq_id 字符向量）、`orientation`（按 `seq_id` 命名的 `1` / `-1` 向量）以及支持度评分明细。若论文要求以某条基因组固定正向置于首行，传入 `reference = "MT108731.1"`。若需遵循系统发育树顺序，可把自动排布作为起点，微调相邻行序并保留有助于解开主区块的 `-1` 链向翻转。
2. **在图注中如实披露 `filter_ggchord_links()` 口径：** 凡是经过过滤的共线性成图，都应在图注写清精确门槛与保留比例——例如 *“展示长度 >= 1,200 bp 且一致性 >= 85% 的 BLASTN 比对；94 条原始记录中保留 14 条”*。在脚本中并存 `raw_hits` 与 `clean_hits`，审稿人追问缺失短比对时随时用 `dplyr::count(raw_hits, seq_id, seq_id2)` 即可核实。
3. **协同精调 `stat_link_bundle()` 与 `stat_link_density()`：** 在 `30–100 kb` 噬菌体基因组上，从 `bins = 10`–`16` 与 `min_bundle = 2` 起步最容易得到清晰不粘连的汇总走廊。搭配 `stat_link_density(bins = 24, normalization = "pair_max")` 后，远缘弱相似序列对的背景热点也能与近缘强同源对一同清晰呈现，不被峰值淹没。
4. **分清 `seq_groups()` 在 `coord_collinear()` 与 `coord_chord()` 中的几何差异：** 这是极易忽略的实用细节！在 `coord_chord()` 中，各组共用同一圆环、仅靠更大的角度 `group_gap` 分隔；而在 `coord_collinear()` 中，同组序列**并排排布在同一条水平行上**（以 `gap` 分隔），不同组则沿垂直方向堆叠（以 `group_gap` 分隔），并由 `geom_seq_group_label(bracket = TRUE, side = "right")` 在右侧统一标注。留意在 `geom_seq_group_label()` 内部的 `label_layout = label_layout_fixed(side = "positive", offset = 8)` 必须使用规范法向值。
5. **什么时候*不*应该过度聚合或过滤：** 排查罕见水平基因转移、单个基因倒位或插入热点时，切勿只看汇总走廊或高阈值过滤图。务必在总览图之后配合局部显示窗口（`layout_sequences(windows = ...)`）或成对点阵图，以 100% 原始全分辨率逐条核查候选区段。

## 高密拥挤场景对症治理决策表 {#density-decision}

| 线性面板症状 | 根本原因 | 推荐解决方式 |
| --- | --- | --- |
| 行间斜向麻花交错 | 行序或正反方向不佳 | `suggest_sequence_layout()` 传入 `layout_sequences()` |
| 大量碎小噪声遮挡主区块 | 直接绘入未筛选原始比对 | `filter_ggchord_links()` + `deduplicate_ggchord_links()` |
| 超过 `50+` 条共线命中黑压压叠成块 | 多边形数量超出肉眼上限 | `stat_link_bundle(bins = 12, min_bundle = 2)` |
| 重叠区间掩盖局部热点分布 | 缺乏密度汇总层 | `stat_link_density(bins = 24, normalization = "pair_max")` |
| 需要按进化支系归拢多条基因组 | 平铺无分组掩盖层级关系 | `seq_groups()` + `group_gap` + `geom_seq_group_label()` |

建议在分析脚本中保持双层对照习惯：正文用筛选或汇总走廊呈现清爽宏观图；排查罕见重排时则另开局部显示窗口（`layout_sequences(windows = ...)`），保留全分辨率原始记录逐条核实。当同一水平行并排超过两条基因组时，可将白色加粗序列名（`geom_seq_label()`）直接居中嵌在彩色 `"band"` 骨架内部，彻底避免相邻序列接缝处的标签与首尾刻度碰擦。

## 让每一次高密简化都经得起同行评审审计 {#density-audit}

每当你对密集多基因组比对做简化——无论是过滤掉低于 `1,200 bp` 的短命中，还是把 `50+` 条共线带汇总成 `12` 条走廊——建议在导出前顺手完成以下三步自检：

1. **按序列对核对过滤前后的命中数：** 用简短的 `dplyr::count(clean_hits, seq_id, seq_id2)` 立刻确认，把 `min_identity_pct` 从 `80` 提高到 `85` 后，是否意外把某条远缘伙伴的*所有*连带都筛空了。
2. **区分“真实生物学缺口”与“阈值效应”：** 将过滤图与在 `raw_hits` 上计算的 `stat_link_density(bins = 24)` 并排对照。如果某段空白在密度图里其实隐约有弱信号，请在图注中如实说明存在低一致性匹配，而不要轻率断言该区域为“特有序列”。
3. **明确 `min_bundle = 2` 的汇总口径：** 记住单条孤立命中会被汇总走廊刻意略过，解读复杂病毒或细菌队列时，务必在图注或补充表里同步附注原始记录总数与保留走廊条数，守住科研透明度。通过以上组合治理，即使面对十余条高相似噬菌体或质粒的海量 BLAST 比对，你依然能够输出既像教科书一样通透清爽、又让每一处精简都完全可回溯的出版级共线性图谱。

## 面向 8–12 条菌株队列的组合治理流水线 {#large-cohorts}

当比较规模从 `4` 条噬菌体扩展到横跨两三个进化支系的 `8–12` 条分离株时，建议严格按以下四步串行处理，避免参数互相干扰：

1. **先做透明的噪声预过滤：** 调用 `filter_ggchord_links()` 与 `deduplicate_ggchord_links()` 清除碎片化偶然命中，防止噪点干扰后续自动排布的权重评估。
2. **再按支持度优化行序与方向：** 使用 `suggest_sequence_layout()`（并可用 `reference = ...` 固定模式株正向），一次性消掉主要跨行交叉。
3. **用支系分组拉开层级结构：** 通过 `seq_groups(by = "clade", order = ...)` 让同支系序列同行并列，用更宽的垂直 `group_gap` 与右侧括号界定进化簇边界。
4. **按拥挤程度切换统计聚合层：** 只要单条连带开始糊成色块，立刻换上 `stat_link_bundle()` 与 `stat_link_density()` 呈现宏观主走廊，同时保留一份全分辨率窗口脚本用于核查罕见局部重排，并将全部过滤阈值与原始行数变化清楚写入脚本注释与图注。这套规范既兼顾了大图宏观叙事的秩序感，也保留了随时下钻原始证据的科研严谨性，在十余株菌的比较队列里同样稳健清晰；日后审稿人要求做敏感性检验时，只需在同一脚本里微调 `min_identity_pct` 门槛即可迅速复核结论稳健性。
