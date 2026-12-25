在四条以上基因组之间运行真实的 BLAST 或 PAF 比对后，动辄会产生数十甚至上百条局部匹配记录。如果把每条原始命中一股脑画出来，弦图中心很快会糊成一团密网，既看不清宏观共线性，也辨认不出真正的演化关系。

比起凭感觉手工删行，`ggchord` 提供了一套全程可追溯的四步高密治理流程：**显式筛选与去重**、**自动减交叉排布**、**统计聚合与热点密度层**，以及**支系分组与弧形括号标注**。

## 用 `suggest_sequence_layout()` 自动减交叉 {#auto-order}

在删掉任何一条比对记录之前，先检查画面杂乱是否只是序列排列顺序或反向互补方向造成的。**`suggest_sequence_layout(sequences, links)`** 会依据比对权重（默认 `weight = "aligned_length"`）自动计算推荐的 `order` 与 `orientation`（`1` / `-1`）向量，直接喂给 `layout_sequences()` 即可使用。

在同一组四条真实噬菌体基因组上，对比打乱顺序并翻转方向（**左**）与自动推荐排布（**右**）的惊人差异：

{{example:chord-auto-order-compare}}

可以看到**右图**中心乱麻瞬间敞开：高亮黄色的高一致性主区块齐整并列，`MT118296.1` 移至紧邻 `MT108731.1` 的位置，`OQ646790.1` 自动翻链消除无谓扭转。你也可以通过 `reference = "MT108731.1"` 固定焦点参考为正向，或用 `min_support` 调节判定翻转的方向失衡门槛。

## 显式筛选与去除冗余连接 {#filtering}

当大量短小噪声命中依然遮挡主要保守共线区块时，请调用 **`filter_ggchord_links()`** 明确设定筛选门槛，并用 **`deduplicate_ggchord_links()`** 去除重复记录——同时务必把所用阈值（如 `min_length`、`min_identity_pct`）写进图注或标题，让读者清楚知道哪些弱信号被过滤掉了：

{{example:chord-filter-dedup}}

与手工删行不同，`filter_ggchord_links()` 会完整保留 `ggchord_link_df` 规范类别与来源证据追踪。留意两侧子图标题中直接打印出的记录数对比——养成在筛选前后核对行数的习惯，能防止某个序列对意外被筛空后误判为“毫无同源性”。

## 用 `stat_link_bundle()` 与 `stat_link_density()` 聚合高密匹配 {#bundling}

如果想保留*全部*比对信息而不绘制成百上千条重叠多边形，可以用以下一层或两层统计几何替代原始 `geom_link_ribbon()`：

- **`stat_link_bundle(bins = 12, min_bundle = 2)`**：将邻近共线命中聚合为汇总走廊，并暴露 **`after_stat(n_members)`** 计算变量用于着色，直观反映每条走廊代表多少条原始记录。
- **`stat_link_density(bins = 24, normalization = "pair_max")`**：按分箱计算每对序列的匹配密度，暴露 **`after_stat(density)`** 用于突出同源热点区域。

{{example:chord-bundle-density}}

两层都直接读取未改动的原始 `links` 表，无需自己编写聚合循环。由于 `normalization = "pair_max"` 分别以每对序列自身的峰值箱归一化，远缘弱相似序列对的热点也能和近缘强同源对一同清晰呈现。

## 高密拥挤场景的对症治理决策表 {#density-decision}

画布杂乱往往源于不同的根本原因。先辨别拥挤属于哪一类，再选用改动最小、科学透明度最高的那一项工具：

| 画面症状 | 根本原因 | 推荐解决方案 |
| --- | --- | --- |
| 粗大连带呈麻花状横穿圆心 | 序列排列顺序或正反方向不佳 | 调用 `suggest_sequence_layout(sequences, links)` 后传入 `layout_sequences()` |
| 大量 `100–300 bp` 碎片噪声掩盖主区块 | 直接绘入未筛选的原始比对表 | 使用 `filter_ggchord_links()` 与 `deduplicate_ggchord_links()` 并注明阈值 |
| 超过 `50` 条真实共线命中叠成黑压压一片 | 单条多边形数量超出肉眼分辨极限 | 改用 `stat_link_bundle(bins = 12, min_bundle = 2)` 并按 `after_stat(n_members)` 着色 |
| 需要全局概览各序列对的热点分布 | 区间重叠掩盖局部命中密集度 | 叠加 `stat_link_density(bins = 24, normalization = "pair_max")` |
| 不同进化支系在圆环上视觉混为一谈 | 统一的 `gap` 无法表达层级关系 | 使用 `seq_groups(by = ...)` + 更大 `group_gap` + `geom_seq_group_label(bracket = TRUE)` |

### `suggest_sequence_layout()` 自动减交叉、显式筛选与支系分组的实操要点

1. **固定焦点参考并解读 `suggest_sequence_layout()` 返回值：** 返回列表包含推荐的 `order`（seq_id 字符向量）、`orientation`（以 `seq_id` 命名的 `1` / `-1` 向量）以及评分摘要。若希望某条核心基因组固定正向朝上放置在 12 点位置，只需传入 `reference = "MT108731.1"`，再把 `order = layout$order, orientation = layout$orientation` 直接交给 `layout_sequences()`。若论文另有系统发育树顺序要求，完全可以把自动结果当作起点再微调相邻条目。
2. **如实记录 `filter_ggchord_links()` 的筛选口径：** 任何经过过滤的科研成图都应在图注中写清阈值与保留比例（例如：*“展示长度 >= 1,000 bp 且一致性 >= 85% 的 BLASTN 命中；94 条原始记录中保留 18 条”*）。在脚本中同时保留 `raw_links` 与 `clean_links` 两个命名对象，核对行数会非常简单可靠。
3. **协同使用 `stat_link_bundle()` 与 `stat_link_density()`：** 在 `30–100 kb` 噬菌体基因组上，`bins = 10`–`16` 最易形成清晰宏观走廊；面对兆碱基染色体可适当提高 `bins` 分箱数。设置 `min_bundle = 2` 可让汇总走廊聚焦在真正重复出现的主干通道上，而 `stat_link_density()` 仍能忠实保留每对序列的背景热点分布。
4. **切勿混淆 `group_gap` 与 `windows` 或 `geom_seq_break()`：** 拉宽 `group_gap` 只是把多条*完整*的不同基因组按支系拉开视觉间距，绝不代表删减或省略了任何碱基。请始终把 `geom_seq_break()` 严格留给 `layout_sequences(windows = ...)` 产生的真实截断窗口。

## 精调 `seq_groups()` 与外围支系括号的实用细节 {#group-tips}

当 `seq_groups()` 将多条基因组划入不同支系、物种或质粒簇后，掌握以下三个小细节就能让外围弧形括号显得干净利落：

- **显式锁定支系顺时针顺序：** 传入 `order = c("Clade A", "Clade B")`，即可从 `start_angle` 起按预期顺时针排列各个进化簇，不受原始数据框因子水平或字母顺序干扰。
- **让 `group_gap` 与 `gap` 保持舒适比例：** 经验上组间间隙 `group_gap` 设为组内 `gap` 的 `2.5–3.5×` 视觉层次最分明（例如组内 `gap = 8°`、组间 `group_gap = 24°`）。差距过小会让分组边界显得含糊，差距过大则会无谓压缩有效序列弧长。
- **将 `geom_seq_group_label()` 配合 `coord_chord(fit = "labels")` 自动容纳括号：** 分组括号与支系名称位于刻度尺和序列名之外，开启 `fit = "labels"` 后坐标系会自动把括号外框纳入取景范围，杜绝贴边裁切。

## 什么时候*不*应该过度聚合或删减命中 {#preserve-raw}

聚合与筛选大幅提升了宏观可读性，但当你正在排查罕见重排、可移动基因岛或单个基因的水平转移事件时，绝不能用汇总走廊替代原始命中核验。推荐在分析脚本中保持**双层对照工作流**：正文中用经过 `filter_ggchord_links()` 或 `stat_link_bundle()` 汇总的**宏观总览弦图**呈现主结构；对可疑热点区段则另开局部**显示窗口**（使用 `layout_sequences(windows = ...)`，见[显示窗口与断口](chord-windows.md)）或成对点阵图，保留原始全分辨率逐条核查。这样既兼顾了出版美观，也守住了科学细节的完整性。

## 用 `seq_groups()` 与弧形括号区分进化支系 {#groups}

当序列分属不同支系、物种或质粒家族时，只需在 `layout_sequences()` 中传入 **`seq_groups(by = "clade", order = c("Clade A", "Clade B"))`**，用 **`group_gap`**（在 `coord_chord()` 中单位为度）拉宽组间间隙，再叠加上 **`geom_seq_group_label(bracket = TRUE)`**：

{{example:chord-groups-brackets}}

沿圆周检查分组结构：

- 同一支系内部（`A1`–`A2` 与 `B1`–`B2`）保持紧凑的 `gap = 10°` 间距。
- `Clade A` 与 `Clade B` 之间由 `group_gap = 28°` 拉开醒目走廊，并由外侧弧形括号清晰界定范围。
- `position_offset_ends(offset = 1.5, offset2 = 1.5)` 让连带两端略微内退，保持彩色分组骨架边缘利落清晰。

特别留意：这张图中**没有任何虚假的 `geom_seq_break()` 断口符号**——四条序列均诚实展示完整 `1..L` 全长，支系区隔完全由布局间隙与分组括号表达。即使日后把支系分组和局部放大窗口结合到同一张复杂弦图中，`geom_seq_break()` 依然只会严格出现在真正被截断的窗口端点处，确保“进化支系间隔”与“序列物理省略”在视觉语义上永远清晰可辨、绝不混淆。每当审稿人询问汇总走廊或过滤后的弦图背后到底有多少条原始比对，直接对 `raw_links` 执行按序列对计数（`dplyr::count(raw_links, seq_id, seq_id2)`）并附在图注或补充表里，即可让每一处视觉简化都做到百分之百公开透明、经得起核查。
