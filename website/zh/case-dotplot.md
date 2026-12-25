对四条完整噬菌体基因组执行全对全比较（共 `16` 个有序单元格）时，精确词匹配与局部比对同时讲述了两层互补的进化证据。先直接浏览完整成图，再分层拆解 `952,368` 对正向 `9`-mer 起始匹配与 `78` 条 BLASTN HSP 是如何干净叠合在同一张矩阵画布上的。

{{figure:case-dotplot}}

**快速读图路线：** 在横轴选取一条查询噬菌体、在纵轴选取一条目标噬菌体。蓝绿色渐变圆点汇总了每个 `1 kb × 1 kb` 方格内的 `9`-mer 精确词匹配密度，锐利的彩色斜线段则表示按阶梯相似度（`0, 50, 80, 90, 95, 100%`）上色的 BLASTN HSP；每格角落数字标注分箱之前的原始精确匹配总数。

## 两种具有不同生物学含义的观测表 {#inputs}

`find_kmer_matches()` 直接从四条完整 FASTA 序列计算出全部 `952,368` 对正向 `9`-mer 起始匹配。为避免近百万散点严重过绘，本旗舰案例将它们按 `1 kb × 1 kb` 格网分箱并用 `geom_point()` 呈现密度（在较短序列或更大 `k` 值下，日常可直接把 `find_kmer_matches()` 传给 `geom_dotplot_point()`）。与此同时，`flagship_dotplot_example$links` 提供了 `78` 条真实 BLASTN HSP（最长跨基因组 HSP 达 `24,856 bp`；`65` 条跨基因组 HSP 中有 `27` 条短于 `1,000 bp`）。

{{snippet:case-dotplot:inputs}}

## 将二维密度分箱铺设在阶梯相似度 HSP 之下 {#drawing}

清晰的图层秩序让两种证据互不干扰：半透明 `1 kb` 密度圆点铺在底层，`geom_dotplot_segment()` 在上层以阶梯 `Identity (%)` 色带与按长度缩放的线宽绘制 HSP，白与浅绿交替的矩形底框把 16 个有序单元格分得井井有条——与仅绘线段的常规 [MUMmer 教程](https://mummer4.github.io/tutorial/tutorial.html) 图谱相比层次更加丰富。

{{snippet:case-dotplot:drawing}}

## 读取拼接坐标轴与真实比对算法的不对称性 {#axes}

横纵两轴完整保留四条噬菌体的真实长度，序列间留出 `4,000 bp` 源单位间隙（`x_gap`、`y_gap`）；每个单元格角落标出分箱前的精确词匹配总数。

{{snippet:case-dotplot:axes}}

前两条噬菌体的对比恰如教科书般展示了“精确搜索”与“启发式比对”的本质区别：互换横纵轴后，精确 `9`-mer 计数在两个方向上分毫不差地等于 **`53,778`**；然而独立运行的 BLASTN 在一个方向上报出 `7` 条 HSP，反向却报出 `8` 条！

{{step:case-dotplot:pair-count}}

## 模板复用要点与完整可复现脚本 {#map}

想把这套旗舰版式套用到自己的病毒或质粒队列，只需把 `genome_comparison_example$sequences` 与 `flagship_dotplot_example$links` 替换为你的 `read_fasta_lengths()` 与 `read_blast()` 读入结果，按每轴 `30–80` 格微调 `bin_width`，并按序列量级同步调整 `x_gap` 与 `13 × 12 in` 导出画布。完整可运行代码如下：

{{example:case-dotplot}}
