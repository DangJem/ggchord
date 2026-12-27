绘制一张完整的比较基因组学论文图，研究者往往被迫在四个互不兼容的软件间来回切换：用圆图脚本画全基因组共线性，用桌面质粒软件画克隆载体图谱，用点阵工具排查重复序列，再用多序列比对查看器检查保守残基——一旦底层数据改动，还得在矢量绘图软件里重新手动拖拽对齐数小时。

**ggchord** 将这套从宏基因组到单碱基的完整工作流统一进 R 与 `ggplot2`。你不必为每种图形另学一套接口，而是使用**同一套视觉语法**，并将所有元素锚定在真实的生物学坐标上（残基使用 `1..L`，碱基间酶切边界使用 `0..L`）。只需更换坐标系，完全相同的序列数据表就能在圆弧弦图、平行基因行、同心质粒环、双轴点阵图和折行字符比对之间无损切换。

<figure class="concept-diagram">
![贯穿宏观基因组、中观质粒与微观单残基比对的统一可组合语法](../assets/diagrams/diagram-multiscale-bridge-zh.png)
<figcaption>从全基因组共线性到单个核苷酸或氨基酸，ggchord 在同一套 ggplot2 语法中融合了独立数据图层、七种坐标系投影与 Fusion 跨尺度桥接。</figcaption>
</figure>

## 为什么科研人员选择 ggchord {#philosophy}

多数序列绘图工具都会迫使你在“省事”与“科学严谨”之间二选一：要么用僵硬的预设模板掩盖坐标细节，要么让你手工换算页面多边形。`ggchord` 恰好站在两者的平衡点上：

- **一套工作流贯通从染色体到单碱基。** 既可沿圆周（`coord_chord()`）或平行直尺（`coord_collinear()`）比较全基因组同源关系，也能绘制高密度质粒图谱与同心载体演进环（`coord_circular()`）、检视重复与倒位结构（`coord_dotplot()`）、展示带香农序列标识的 DNA/蛋白字符比对（`coord_grid()`），还能用 `ggchord_fusion()` 将跨尺度面板精确桥接在同一版面中。
- **天然可重复。** 序列长度、基因注释、BLAST/PAF 比对与定量信号都保留在普通 R 数据框中。当审稿人要求翻转某条序列、调整分支顺序或缩放到 85 mm 单栏期刊尺寸时，只需修改一行代码，不必手工重排整张图。
- **原生的 `ggplot2` 组合能力。** 数据视觉编码归 `aes()` 与 `scale_*()`，版式风格归 `theme_*()`，多个同类图层可以自由叠加而互不覆盖。

## 用五行代码读懂基本语法 {#origins}

本入门版块尽量克制代码，先帮你建立整体心智模型。下面这段极简代码足以展现 `ggchord` 与标准 `ggplot2` 一脉相承的结构：

```r
ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links
  ) +
  coord_chord()
```

每一行只负责一件事：

1. **`ggchord()`** 登记参考序列及其真实全长。
2. **`geom_seq_arrow()`** 将参考序列绘制为带刻度的方向骨架。
3. **`geom_gene()`** 与 **`geom_link_ribbon()`** 各自读取独立的基因表和连接表，无需把 `genes` 与 `links` 硬拼进同一张表。
4. **`coord_chord()`** 决定这些标尺如何在画布上投影——只需把最后一行替换成 `coord_collinear()`、`coord_spokes()` 或 `coord_sankey()`，就能用不同几何视角审视完全相同的生物学证据。

## 本版块导读 {#history}

如果你是初次接触 `ggchord`，推荐依次浏览以下四篇短文，再开始动手处理真实生物信息学数据：

- **[设计哲学与核心理念](design-philosophy.md)**——支撑 `ggchord` 科学准确性的四项契约：不可变的生物学坐标、独立图层、显式映射与物理毫米布局。
- **[八类视图与视觉语汇](visual-vocabulary.md)**——七大坐标系与 Fusion 的选图指南，以及六种通用视觉记号的读法。
- **[发展历程与架构演进](ggchord-history.md)**——`ggchord` 如何从早期圆弧弦图逐步演化为 `v0.50.0` 统一分层引擎。
- **[徽标故事：《萬序歸弦圖》](logo-story.md)**——徽标背后的寓言典故、构图象征与视觉意象。

## 准备动手画图了吗？ {#questions}

如果想立刻在 R 中运行代码，请直接进入[开始使用](installation.md#layers)安装软件包并保存你的第一张图；如果手头已有 FASTA、GFF3、GenBank、BLAST、PAF、BED 或 VCF 文件，请前往[数据与操作](formats.md)。

<span id="addresses"></span><span id="ideas"></span><span id="detail"></span>
