在横向查询轴和纵向目标轴上各选一条参考序列。两者相交的矩形中，一个点汇总一个分箱内完全相同的九字母词的起点对，一条线表示已报告的一段局部比对（HSP）。十六个矩形覆盖四条参考的所有有序组合，包括每条参考与自身的比较。

## 读懂两种观测 {#inputs}

四条完整 FASTA 记录为散点提供原始依据。`find_kmer_matches()` 共检出 952,368 对正向 9-mer 词起始配对。为了避免直接叠绘近百万个原始点，本旗舰案例按 1 kb × 1 kb 网格统计频次并用 `geom_point()` 叠加分箱密度层；日常对较短序列或较大 `k` 值绘图时，直接将 `find_kmer_matches()` 传给 `geom_dotplot_point()` 即可，无需手工分箱。

第二张表 `flagship_dotplot_example$links` 保存十六次归档比较中 BLASTN 原样报告的 78 条 HSP 及其一致性。不同参考之间最长的一条 HSP 跨越 24,856 bp；65 条跨参考 HSP 中有 27 条不到 1,000 bp。局部比对和精确短词让读者从两个角度观察同一对序列。

{{snippet:case-dotplot:inputs}}

青绿色点越深，该分箱的起点对越多。线段颜色表示 HSP 一致性，阶梯色条标出 0、50、80、90、95 和 100%，每一段的宽度对应其百分比区间。线宽表示 HSP 长度，单位为 bp。白色和浅绿色交替的矩形分隔不同参考组合。只画已报告线段时，图面的疏密会不同，可以对照 [MUMmer 教程](https://mummer4.github.io/tutorial/tutorial.html)。

{{snippet:case-dotplot:drawing}}

<a id="small-example"></a>

## 读取格内计数和两条坐标轴 {#layers}

横轴和纵轴都按各条参考的实际长度绘制，图面用 4,000 bp 的空隙分隔相邻参考。每格角落的数字是该格分箱前的全部精确起点对数。

{{snippet:case-dotplot:axes}}

看前两条参考。调换横纵轴后，两种顺序各有 53,778 对短词起点。独立运行的区间比对一组报告了七条 HSP，调换顺序后是八条。

{{step:case-dotplot:pair-count}}

<a id="reading"></a>

## 完整代码与效果图 {#map}

代码使用 ggchord 开发版随包提供的绘图表，画布为 13 × 12 英寸。[点图入门教程](dotplot.md#words)用两段更短的仙人掌属序列示范，如何在每一对短词匹配起点处画出一个点。

{{example:case-dotplot}}

<a id="words"></a>
