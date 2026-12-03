从四条参考序列的总览找到一条实测比对，再放大它所在的基因组窗口。最后一个面板展示附近一条编码序列（CDS）开头的 60 个碱基。六个面板各自保留来源坐标。

<a id="map"></a>

## 完整图与 R 脚本 {#map}

完整图使用 16 × 14 英寸画布、120 dpi。可打开大图读取标签，或用[配套 R 包](../../)运行图旁的脚本，复现绘图对象。

{{example:case-fusion}}

<a id="reading"></a>

## 沿图追踪来源记录 {#reading}

先读 A（弦图）、B（共线性图）与 C（径向图）。六条 HSP 和十二条选中的 CDS 构成总览。跨面板连带标记选定的源区间对应，其图例与面板内连带的一致性标度分别阅读。

在 D 中，HSP 位于 MT118296.1 的 7,922–10,392 bp 和 OQ646790.1 的 11,415–13,891 bp。E 在两端各扩展 800 bp，因而 OQ646790.1 的窗口覆盖 10,615–14,691 bp。沿虚线从 E 中的 CDS 找到 F，其中展示该 CDS 开头的 60 个碱基，位于来源参考的 11,006–11,065 bp，在这条 HSP 的上游。

<a id="small-example"></a>

## 先试画简图 {#small-example}

先在[双面板指南](fusion.md)中排好示意参考 A 的圆和 B 的行，再在完整案例中比较真实源区间连带与标出放大窗口的引线。

{{preview:fusion-panels}}

<a id="inputs"></a>

## 来源记录与展示选择 {#inputs}

公开脚本读取 `flagship_fusion_example`。其中每对序列各取一条长度最接近 4,000 bp 的 HSP，每条序列各取三条 CDS，并保留实际窗口与字符单元。两次 `fusion_magnify_manual()` 调用分别关联已经准备好的 D→E、E→F 详图。

[数据选取脚本](../../data-raw/generate_flagship_data.R) · [输入文件与校验和](../../data-raw/flagship-data-sources.tsv)
