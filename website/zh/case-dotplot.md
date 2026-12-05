在横向查询轴和纵向目标轴上各选一条参考序列。两者相交的矩形中，一个点表示两条正向序列里完全相同的九字母词的起点，一条线表示已报告的一段局部比对（HSP）。十六个矩形覆盖四条参考的所有有序组合，包括每条参考与自身的比较。

## 读懂两种观测 {#inputs}

点来自四份完整的 FASTA 记录。只要一对匹配的任一端起于各自序列的第 1、41、81 等位置，`flagship_dotplot_example$word_matches` 就保留这对起点一次。横纵轴采用同一抽样规则，调换两轴时点数仍然对称，画面也容易阅读。共保留 40,960 对匹配，其中 25,308 对位于不同参考之间。

第二张表 `flagship_dotplot_example$links` 保存十六次归档比较中 BLASTN 原样报告的 78 条 HSP 及其一致性。不同参考之间最长的一条 HSP 跨越 24,856 bp；65 条跨参考 HSP 中有 27 条不到 1,000 bp。局部比对和精确短词让读者从两个角度观察同一对序列。

{{snippet:case-dotplot:inputs}}

青绿色点的深浅表示它所在的 1 kb × 1 kb 方格里有多少个已显示的匹配起点。颜色越深，附近的匹配越集中。暖色线段的色阶表示每条 HSP 的一致性百分比。读图时请分别看两个图例。只画已报告线段时，图面的疏密会不同，可以对照 [MUMmer 教程](https://mummer4.github.io/tutorial/tutorial.html)。

{{snippet:case-dotplot:drawing}}

<a id="small-example"></a>

## 阅读格内数字与两把尺子 {#layers}

横轴和纵轴都按各条参考的实际长度绘制，图面用 4,000 bp 的空隙分隔相邻参考。每格左上角的数字是该格绘制的短词起点对总数，也包括缩小图像后彼此遮住的点。

{{snippet:case-dotplot:axes}}

看前两条参考。调换横纵轴后，两个方向各有 2,624 对短词起点；独立运行的区间比对正向报告了七条 HSP，调换后则是八条。

{{step:case-dotplot:pair-count}}

<a id="reading"></a>

## 完整代码与效果图 {#map}

代码使用 ggchord 开发版随包提供的绘图表，画布为 13 × 12 英寸。[点图入门教程](dotplot.md#words)用两段更短的仙人掌属序列示范，如何在每一对短词匹配起点处画出一个点。

{{example:case-dotplot}}

<a id="words"></a>
