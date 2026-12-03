从左列的查询区间追踪到右列的目标区间。四条来源序列都可以在两列出现，同一条参考序列在两列使用相同的标识和骨架颜色。

<a id="map"></a>

## 完整图与 R 脚本 {#map}

完整图使用 10 × 16 英寸画布、144 dpi。可打开大图读取标签，或用[配套 R 包](../../)运行图旁的脚本，复现绘图对象。

{{example:case-sankey}}

<a id="reading"></a>

## 沿图追踪来源记录 {#reading}

选一条带，先读左侧区间，再按右侧目标序列的刻度核对另一端。带端宽度反映该参考上的区间跨度。骨架在另一列重复出现，为同一条序列提供另一个显示位置。

两列的 CDS 名称均朝外排布。图中为这些标签指定了显示实例，因此改变列间距时，骨架与各自的标签一起移动。带在页面上的横向位置不表示数量或流量。

<a id="small-example"></a>

## 先试画简图 {#small-example}

[双列指南](sankey.md)用两条示意带从左侧 A 连到右侧 B。看清它们的宽度，再比较完整案例中的实际区间。

{{preview:first-sankey}}

<a id="inputs"></a>

## 来源记录与展示选择 {#inputs}

此图使用 `flagship_comparison_example$sankey`，沿用[平行行比较](case-collinear.md)中的七条相邻行 HSP、三条跨行 HSP，以及 16 条 CDS。换成双列布局后，输入表中的端点坐标仍可逐条对应。

[数据选取脚本](../../data-raw/generate_flagship_data.R) · [输入文件与校验和](../../data-raw/flagship-data-sources.tsv)
