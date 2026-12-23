<!-- Generated from website/readme-template.md and website/readme-text.json. -->
<p align="center">
  <img src="man/figures/logo.png" alt="ggchord" width="280">
</p>

🌐 **切换语言** · [English](README.md) · [现代汉语](README-Hans.md)

# ggchord

用 R 比较序列，从基因组总览一直读到局部的碱基。ggchord 按序列位置绘制基因、比对连带和定量轨道。同一段区间可以在弦图、平行排列的序列或放大的局部图中找到。

> [!IMPORTANT]
> 当前源码在 **v0.50.0-beta.2** 开发分支上继续完善，目标正式版为 v0.50.0。`v0.50.0-beta.2` 是开发标签；R 显示的是 `DESCRIPTION` 的 `Version` 字段，使用数字版本 `0.49.9002`。它排在 `0.50.0` 之前，但不能唯一标识某个源码修订。v0.50.0 重构与 v0.29.0 及以前版本不兼容，不提供兼容层或弃用过渡期。如果现有脚本仍使用旧 API，请固定使用 GitHub 发布版 **v0.29.0**。试用开发版时，请配套使用同一份源码、文档和示例。

[绘制第一张图](#quick-start) · [开发版教程](vignettes/ggchord_guide_hans.Rmd) · [已发布网站（独立快照）](https://dangjem.github.io/ggchord/)

<a id="modules"></a>
## 四个绘图模块

| 模块 | 主要用途 | 视图 |
| --- | --- | --- |
| [I · 多序列关系](#multi-sequence) | 比较不同参考序列上的匹配区间与基因顺序。 | Chord · Collinear · Spokes · Sankey |
| [II · 单序列圆图](#single-sequence) | 沿一个分子的圆周查找基因、引物和切口。 | Circular |
| [III · 序列点阵图](#alignment) | 在查询轴和目标轴上查看局部匹配的位置与方向。 | Dotplot |
| [IV · 多视图组合](#composition) | 按序列名和区间，将总览与局部详图相连。 | Fusion |

<a id="examples"></a>
## 真实数据综合示例

<a id="multi-sequence"></a>
### I · 多序列关系

<table>
  <tr>
    <td width="50%"><strong>Chord · 四条基因组的关系总览</strong><br><a href="man/figures/readme/showcasechord.png"><img src="man/figures/readme/showcasechord.png" alt="四条基因组的弦图旗舰：基因标签与比对连接带" width="460"></a><br>比较四条基因组参考。基因箭头显示链向，连带按原始比对一致性着色。</td>
    <td width="50%"><strong>Collinear · 顺序、方向与跨行连接</strong><br><a href="man/figures/readme/showcasecollinear.png"><img src="man/figures/readme/showcasecollinear.png" alt="四条基因组的共线性旗舰：分链基因与跨行连接带" width="460"></a><br>平行排列的序列共用碱基对标尺。顺着连带从一行读到下一行，可以比较匹配区段的先后顺序。</td>
  </tr>
</table>

<table>
  <tr>
    <td width="50%"><strong>Radial · 径向辐条上的共线性</strong><br><a href="man/figures/readme/flagradial.png"><img src="man/figures/readme/flagradial.png" alt="从四基因组弦图派生的 Radial 旗舰" width="460"></a><br>每根辐条承载一条参考序列。沿连带从一根辐条读到另一根，可以找到对应的区间。</td>
    <td width="50%"><strong>Sankey · 镜像双列中的来源区间</strong><br><a href="man/figures/readme/flagsankey.png"><img src="man/figures/readme/flagsankey.png" alt="从四基因组共线性图派生的 Sankey 旗舰" width="460"></a><br>每条参考在查询列和目标列各出现一次。连带的颜色表示比对中相同字母的百分比。</td>
  </tr>
</table>

<a id="single-sequence"></a>
### II · 单序列圆图

<a href="man/figures/readme/completeduet.png"><img src="man/figures/readme/completeduet.png" alt="pETDuet-1 圆图，含特征、引物和酶切位点标签" width="460"></a>

pETDuet-1 圆图沿同一条参考绘制基因、引物箭头与酶切位点标签。图中使用 58 条酶切观测，同一切口的标签合并显示。

<a id="alignment"></a>
### III · 序列点阵图

<a href="man/figures/readme/flagdotplot.png"><img src="man/figures/readme/flagdotplot.png" alt="相同四条参考序列的短词匹配点与局部比对线段组成的四乘四矩阵" width="460"></a>

四条参考序列的 16 种比较将全部 952,368 对正向九字母短词起点按 1 kb × 1 kb 分箱计数。青绿色点越深，该分箱的起点对越多。78 条已报告局部比对的阶梯色条表示一致性，线宽表示长度。

<a id="composition"></a>
### IV · 多视图组合

<a href="man/figures/readme/flagfusion.png"><img src="man/figures/readme/flagfusion.png" alt="六个面板展示基因组比对、局部窗口及附近一条 CDS 的前 60 个碱基" width="460"></a>

先比较弦图（A）、横向桑基图（B）和径向图（C）。然后在四行共线性总览（D）上找到所选位置，沿引线读到局部基因（E），再看 OQ646790.1 上相应编码序列的前 60 个碱基（F，第 11,006–11,065 位）。

[输入文件](examples/) · [绘图源码](tools/make-readme-plots.R) · [数据制备](data-raw/) · [数据来源与归属](website/ASSET-SOURCES.md)

<a id="get-started"></a>
## 开始使用

<a id="installation"></a>
### 安装

请使用与这份 README 对应的源码。在 GitHub 上打开你要复现的提交，下载该提交的源码压缩包。解压后，在含 `DESCRIPTION` 的目录启动 R。如果已有本地源码，直接在该目录启动 R。

```r
install.packages("remotes")
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
```

在新的会话中用 `packageVersion("ggchord")` 核对版本。已发布版本见 [GitHub Releases](https://github.com/DangJem/ggchord/releases)。

<a id="quick-start"></a>
### 绘制第一张图

序列 A 长 100 bp，B 长 80 bp。第一张表记录两条序列的全长。第二张表只有一条记录，表示 A 的第 20–40 位与 B 的第 30–50 位匹配。

```r
library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 40, seq_id2 = "B", start2 = 30, end2 = 50)

comparison <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit
  ) +
  geom_seq_label(aes(label = seq_id)) +
  coord_chord()
comparison
```

<a href="man/figures/readme/readme-first-plot.png"><img src="man/figures/readme/readme-first-plot.png" alt="A、B 两支序列箭头围成两段圆弧，一条连带把 A 的第 20–40 位与 B 的第 30–50 位相连。" width="540"></a>

沿连带看两支箭头上的刻度，就能找到表中记录的两段位置。把代码中的 `coord_chord()` 换成 `coord_collinear()`，即可把同一对区间排成平行行来比较。

<a id="output"></a>
### 预览与保存

下方命令按上图的实际尺寸预览和保存，两次绘图都为标签留出同样的空间。

```r
view_ggchord(comparison, width = 7, height = 5, units = "in")
library(ggplot2)
ggsave("ggchord.png", comparison, width = 7, height = 5, units = "in", dpi = 144)
```

<a id="design-inspiration"></a>
## 设计借鉴

**从表格到图层。** ggchord 采用 [ggplot2](https://ggplot2.tidyverse.org/) 的分层绘图语法。序列表给出标尺，观测表提供要画的标记，坐标系决定它们在图上的位置。匹配两端的字段沿用 [BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/) 对查询端和目标端的命名。选取或翻转一段区间时，序列、特征和连接仍需彼此对应，这一设计借鉴了 [gggenomes](https://thackl.github.io/gggenomes/) 的多表结构。

**比较基因组与基因顺序。** [Circos](https://circos.ca/) 展示了怎样用扇区和连带在圆周上呈现区间关系。项目也对照了 [circlize](https://jokergoo.github.io/circlize_book/book/) 的同心轨道布局和 [trackViewer](https://bioconductor.org/packages/trackViewer/) 的定量轨道。在线性视图中，[clinker](https://github.com/gamcil/clinker) 展示了如何用箭头和连接读出保守的基因顺序。[gggenes](https://wilkox.org/gggenes/) 和 [genoPlotR](https://genoplotr.r-forge.r-project.org/) 则为箭头方向、区段对齐和基因组标尺提供了参照。

**让标签容易辨认。** 早期的注释放置借鉴了 [DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer)。后续工作比较了 [CGView.js](https://js.cgview.ca/) 怎样沿圆周排列相邻标签，以及 [ggrepel](https://ggrepel.slowkow.com/reference/geom_text_repel.html) 怎样把文字的实际尺寸纳入避让。按最终导出尺寸预览图形的做法借鉴了 [ggview](https://github.com/idmn/ggview)。

**从总览读到局部。** 早期 Fusion 设计研究了 [patchwork](https://patchwork.data-imaginist.com/articles/guides/layout.html) 的面板命名与共用图例，也比较了 [aplot](https://yulab-smu.top/aplot/) 对齐相邻图的方式。[ggmagnify](https://hughjonesd.github.io/ggmagnify/) 为在总览上指明插图放大了哪个区段提供了视觉参考。Fusion 依据面板、序列及来源区间，确定每条连接线两端的位置。

**逐列阅读字母。** 紧凑的字符比对格借鉴了 [ggmsa](https://bioconductor.org/packages/ggmsa/)。核苷酸和氨基酸的化学性质配色采用了它的部分色值，[包内说明记录了来源与署名](inst/NOTICE)。设计调研也比较了 [ggseqalign](https://bioconductor.org/packages/ggseqalign/) 的成对比对图和 [ggseqlogo](https://omarwagih.github.io/ggseqlogo/) 对各列字符分布的概括，并将 [Jalview](https://www.jalview.org/) 与 [ESPript](https://espript.ibcp.fr/ESPript/ESPript/) 列为比对注释的延伸参考。

[问题反馈](https://github.com/DangJem/ggchord/issues) · [MIT 许可证](inst/licenses/LICENSE.md)
