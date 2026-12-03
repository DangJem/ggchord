从四条参考的总览开始，沿一条实测比对进入局部窗口，最后找到 60 个实际记录的来源碱基。六个面板采用不同尺度，并分别保留来源坐标。

<a id="map"></a>

## 完整图与 R 脚本 {#map}

完整图使用 16 × 14 英寸画布、120 dpi。可打开大图读取标签，或用[配套 R 包](../../)运行图旁的脚本，复现绘图对象。

{{example:case-fusion}}

<a id="reading"></a>

## 沿图追踪来源记录 {#reading}

先读 A（弦图）、B（共线性图）与 C（径向图）。六条 HSP 和十二条选中的 CDS 构成总览。跨面板连带标记选定的源区间对应，其图例与面板内连带的一致性标度分别阅读。

在 D 中，选中区间位于 MT118296.1 的 7,922–10,392 bp 和 OQ646790.1 的 11,415–13,891 bp。沿窗口边框进入 E，其刻度沿用基因组坐标。再按虚线引导线定位 F 所示的 60 个实际碱基，字母取自来源序列。

<a id="small-example"></a>

## 先试画简图 {#small-example}

先在[双面板指南](fusion.md)中排好两个独立视图，再回到这里把真实源区间连带与标识放大窗口的边框和引线作对照。

{{preview:fusion-panels}}

<a id="inputs"></a>

## 来源记录与展示选择 {#inputs}

公开脚本读取 `flagship_fusion_example`。其中每对序列各取一条长度最接近 4,000 bp 的 HSP，每条序列各取三条 CDS，并保留实际窗口与字符单元。两次 `fusion_magnify_manual()` 调用分别关联已经准备好的 D→E、E→F 详图。

[数据选取脚本](../../data-raw/generate_flagship_data.R) · [输入文件与校验和](../../data-raw/flagship-data-sources.tsv)
