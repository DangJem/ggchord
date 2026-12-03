从骨架向外阅读这张 2,686 bp 的 pUC19 圆图。九条区间特征和限制性切口注释共用这条完整的环形参考。

<a id="map"></a>

## 完整图与 R 脚本 {#map}

完整图使用 10 × 8 英寸画布、110 dpi。可打开大图读取标签，或用[配套 R 包](../../)运行图旁的脚本，复现绘图对象。

{{example:case-circular}}

<a id="reading"></a>

## 沿图追踪来源记录 {#reading}

先找负链上 146 至 469 bp 的 lacZα 编码区，将它的箭头和标签与其他注释对照。重叠区间分道排布；文字即使移开，也仍然绑定相应的特征本体。

从圈外的引线回到对应切口边界。39 条记录合计占据 33 个带标签的边界，同一处可合并多个酶名。九条区间注释中含有引物结合特征，而独立记录参考引物的表有零行。

<a id="small-example"></a>

## 先试画简图 {#small-example}

[单序列指南](circular.md)用 100 bp 的教学圆环展示骨架的起点和方向。[质粒图谱集](plasmid-catalog.md)将 pUC19 的完整绘图方法用于另外十二条有来源记录的参考。

{{preview:puc-backbone}}

<a id="inputs"></a>

## 来源记录与展示选择 {#inputs}

下载脚本选取 `flagship_circular_example$references[["pUC19"]]`，并调用[随包安装的绘图配方](../../inst/examples/plasmid-map.R)。配方中可查到绘制特征、切口与引物的公开图层调用。特征保留原始链向和分段记录，切口边界与识别跨度的起点分别记录。

[数据选取脚本](../../data-raw/generate_flagship_data.R) · [输入文件与校验和](../../data-raw/flagship-data-sources.tsv)
