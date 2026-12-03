四条完整参考序列构成 4 × 4 个有序查询–目标组合。每条原始 HSP 绘成一条线段，32 条输入记录全部保留。

<a id="map"></a>

## 完整图与 R 脚本 {#map}

完整图使用 13 × 12 英寸画布、144 dpi。可打开大图读取标签，或用[配套 R 包](../../)运行图旁的脚本，复现绘图对象。

{{example:case-dotplot}}

<a id="reading"></a>

## 沿图追踪来源记录 {#reading}

找到 MT108731.1 列与 MT118296.1 行交叉的一格，其中有七条 HSP；其镜像格收到零条记录。输入对六对无序组合各提供一个比对方向，没有补做反向副本或自身比对。空格显示这批输入证据的覆盖情况。

颜色表示记录的一致性百分比，线宽表示比对长度。线段斜率由生物学方向和两条轴的显示方向共同决定。轴上两个参考之间的间隔不对应来源碱基。

<a id="small-example"></a>

## 先试画简图 {#small-example}

先用[单线段点图](dotplot.md)在示意参考 A 和 B 上找到四个端点坐标，再回到完整矩阵追踪一条实际 HSP。

{{preview:first-dotplot}}

<a id="inputs"></a>

## 来源记录与展示选择 {#inputs}

脚本使用 `flagship_dotplot_example$links` 与 `flagship_dotplot_example$cell_labels`。后者保存间隔为 4,000 bp 时的格内计数和文字位置。调整轴顺序或间隔后应重新计算这些位置。连带使用的汇总区间缺少绘制点图所需的逐条 HSP 端点证据。

[数据选取脚本](../../data-raw/generate_flagship_data.R) · [输入文件与校验和](../../data-raw/flagship-data-sources.tsv)
