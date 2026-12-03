哪些比对区间在平行的骨架上保持相同次序？先读四条参考各自的 bp 刻度，再沿连带查看各行之间的对应。

<a id="map"></a>

## 完整图与 R 脚本 {#map}

完整图使用 12 × 8 英寸画布、144 dpi。可打开大图读取标签，或用[配套 R 包](../../)运行图旁的脚本，复现绘图对象。

{{example:case-collinear}}

<a id="reading"></a>

## 沿图追踪来源记录 {#reading}

从相邻两行间一条实线轮廓的连带开始。沿两侧边缘观察原始区间在各条参考上的长度，再找一条跨越中间行的虚线轮廓。绕行使远距离连接便于辨认，其端点仍对应原来的来源区间。

在一行内以 10,000 bp 比例尺比较距离。CDS 箭头给出链向和基因次序，连带使用单独的一致性图例。即使文字为避让而移开，标签仍关联原有 CDS。

<a id="small-example"></a>

## 先试画简图 {#small-example}

先用[双行示例](collinear.md)比较示意参考 A 和 B 上一宽一窄的区间，再回到完整图追踪跨越间隔行的实际区间。

{{preview:first-collinear}}

<a id="inputs"></a>

## 来源记录与展示选择 {#inputs}

脚本使用 `flagship_comparison_example$collinear`。七条 HSP 连接相邻行，另有三条跨行。四条参考的全长和选中的 16 条 CDS 与[双列案例](case-sankey.md)相同；行序决定哪些连接需要跨行。

[数据选取脚本](../../data-raw/generate_flagship_data.R) · [输入文件与校验和](../../data-raw/flagship-data-sources.tsv)
