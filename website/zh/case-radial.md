任选一根辐条，沿其比对关系定位到其他参考序列。此图与[弦图案例](case-chord.md)使用相同的 12 条 HSP 和 20 条 CDS。

<a id="map"></a>

## 完整图与 R 脚本 {#map}

完整图使用 12 × 10.5 英寸画布、144 dpi。可打开大图读取标签，或用[配套 R 包](../../)运行图旁的脚本，复现绘图对象。

{{example:case-radial}}

<a id="reading"></a>

## 沿图追踪来源记录 {#reading}

从序列名沿辐条向内读，利用这根辐条上的刻度寻找一条 CDS 或一个连带端点。实线轮廓连接相邻辐条；虚线轮廓连接不相邻的辐条，并向外绕过中间辐条。

将 MT108731.1 与 MT118296.1 之间的连带同弦图对照。两幅图设置的显示方向有所不同，两端仍保留各自的参考标识和 bp 区间，可以回到同一条比对记录核查。

<a id="small-example"></a>

## 先试画简图 {#small-example}

在[辐条示例](radial-synteny.md)中追踪从 A 到 B、C 的两对示意区间，再回到完整图，对照参考图例查找具名基因组。

{{preview:first-radial}}

<a id="inputs"></a>

## 来源记录与展示选择 {#inputs}

脚本读取 `flagship_comparison_example$radial`。参考次序决定辐条之间的相邻关系，此图从 45 度起排并留出中心空隙。轮廓线型按辐条之间的序位距离映射，连带填色表示比对一致性。

[数据选取脚本](../../data-raw/generate_flagship_data.R) · [输入文件与校验和](../../data-raw/flagship-data-sources.tsv)
