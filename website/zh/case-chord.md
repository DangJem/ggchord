四条基因组序列之间有哪些区间相互匹配？先沿一条连带从查询区间读到目标区间，再沿两条骨架查找附近的编码序列。

<a id="map"></a>

## 完整图与 R 脚本 {#map}

完整图使用 12 × 10 英寸画布、144 dpi。可打开大图读取标签，或用[配套 R 包](../../)运行图旁的脚本，复现绘图对象。

{{example:case-chord}}

<a id="reading"></a>

## 沿图追踪来源记录 {#reading}

先按骨架颜色找到 MT108731.1 和 MT118296.1。一条局部比对片段（HSP）把前者的 26,298–51,139 bp 与后者的 7,121–31,959 bp 相连。带的两端覆盖这两个区间，填色表示一致性百分比。单独的 Strand 图例说明各 CDS 箭头的链向。

把一条 CDS 箭头与同一骨架上的刻度方向对照。图中有两条参考序列反向显示，原始坐标和生物学链向仍可在输入表中查到。骨架弯曲与连带绕行改变两端之间的可见路径。

<a id="small-example"></a>

## 先试画简图 {#small-example}

在[单条连带示例](multi-sequence-links.md)中，先用 A 和 B 追踪一对示意区间，再用同样的读法查看上面完整图中的实际 HSP。

{{preview:first-chord}}

<a id="inputs"></a>

## 来源记录与展示选择 {#inputs}

公开脚本读取 `flagship_comparison_example$chord`，绘出四条完整参考、12 条 HSP 和 20 条 CDS。来源筛选保留长度至少 900 bp 且一致性至少 75% 的 HSP，再从每对序列中选取最长的至多三条。选中的 CDS 保留原始链向。

[数据选取脚本](../../data-raw/generate_flagship_data.R) · [输入文件与校验和](../../data-raw/flagship-data-sources.tsv)
