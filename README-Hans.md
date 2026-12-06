<!-- Generated from website/readme-template.md and website/readme-text.json. -->
<p align="center">
  <img src="man/figures/logo.png" alt="ggchord" width="280">
</p>

🌐 **切换语言** · [English](README.md) · [现代汉语](README-Hans.md)

# ggchord

用 R 比较序列，从基因组总览一直读到局部的碱基。ggchord 按序列位置绘制基因、比对连带和定量轨道。同一段区间可以在弦图、平行排列的序列或放大的局部图中找到。

> [!IMPORTANT]
> 本页和下方教程使用 **v0.50.0-beta.1 的 API**。运行示例前，请先[安装测试版](#installation)。[GitHub 正式版 v0.29.0](https://github.com/DangJem/ggchord/releases/tag/v0.29.0)和 [CRAN 版 v0.28.2](https://CRAN.R-project.org/package=ggchord)使用早期绘图接口。

[绘制第一张图](#quick-start) · [开发版教程](vignettes/ggchord_guide_hans.Rmd) · [已上线的网站（v0.28.2）](https://dangjem.github.io/ggchord/)

<a id="modules"></a>
## 四个绘图模块

| 模块 | 主要用途 | 视图 |
| --- | --- | --- |
| [I · 多序列关系](#multi-sequence) | 比较不同参考序列上的匹配区间与基因顺序。 | Chord · Collinear · Radial · Sankey |
| [II · 单序列圆图](#single-sequence) | 沿一个分子的圆周查找基因、引物和切口。 | Circular |
| [III · 序列比对点图](#alignment) | 在查询轴和目标轴上查看局部匹配的位置与方向。 | Dotplot |
| [IV · 多视图组合](#composition) | 按序列名和区间，将总览与局部详图相连。 | Fusion |

<a id="examples"></a>
## 真实数据综合示例

<a id="multi-sequence"></a>
### I · 多序列关系

<table>
  <tr>
    <td width="50%"><strong>Chord · 四条基因组的关系总览</strong><br><a href="man/figures/showcasechord.png"><img src="man/figures/showcasechord.png" alt="四条基因组的弦图旗舰：基因标签与比对连接带" width="460"></a><br>比较四条基因组参考。基因箭头显示链向，连带按原始比对一致性着色。</td>
    <td width="50%"><strong>Collinear · 顺序、方向与跨行连接</strong><br><a href="man/figures/showcasecollinear.png"><img src="man/figures/showcasecollinear.png" alt="四条基因组的共线性旗舰：分链基因与跨行连接带" width="460"></a><br>平行排列的序列共用碱基对标尺。顺着连带从一行读到下一行，可以比较匹配区段的先后顺序。</td>
  </tr>
</table>

<table>
  <tr>
    <td width="50%"><strong>Radial · 径向辐条上的共线性</strong><br><a href="man/figures/flagradial.png"><img src="man/figures/flagradial.png" alt="从四基因组弦图派生的 Radial 旗舰" width="460"></a><br>每根辐条承载一条参考序列。沿连带从一根辐条读到另一根，可以找到对应的区间。</td>
    <td width="50%"><strong>Sankey · 镜像双列中的来源区间</strong><br><a href="man/figures/flagsankey.png"><img src="man/figures/flagsankey.png" alt="从四基因组共线性图派生的 Sankey 旗舰" width="460"></a><br>每条参考在查询列和目标列各出现一次。连带的颜色表示比对中相同字母的百分比。</td>
  </tr>
</table>

<a id="single-sequence"></a>
### II · 单序列圆图

<a href="man/figures/showcaseplasmid.png"><img src="man/figures/showcaseplasmid.png" alt="pETDuet-1 圆图，含特征、引物和酶切位点标签" width="460"></a>

在 pETDuet-1 圆图上，紫色引线指向引物箭头，灰色引线与骨架外缘相接的位置就是切口边界。图中的两条 ATG 注释均为 3 bp 的短箭头。这张密集图使用 139 条酶观测。[手册中的圆图](man/figures/completeduet.png)选用其中 58 条，以较小画幅展示同一质粒。

<a id="alignment"></a>
### III · 序列比对点图

<a href="man/figures/flagdotplot.png"><img src="man/figures/flagdotplot.png" alt="相同四条参考序列的短词匹配点与局部比对线段组成的四乘四矩阵" width="460"></a>

四条参考序列两两比较，也各自与自身比较。16 格中共显示抽样保留的 40,960 对相同九字母词的起点。青绿色越深，表示该 1 kb × 1 kb 方格内的匹配起点越多。78 条已报告局部比对用线段表示；阶梯色标表示一致性百分比，线宽表示比对长度。

<a id="composition"></a>
### IV · 多视图组合

<a href="man/figures/flagfusion.png"><img src="man/figures/flagfusion.png" alt="六个面板展示基因组比对、局部窗口及附近一条 CDS 的前 60 个碱基" width="460"></a>

先比较弦图（A）、横向桑基图（B）和径向图（C）。然后在四行共线性总览（D）上找到所选位置，沿引线读到局部基因（E），再看 OQ646790.1 上相应编码序列的前 60 个碱基（F，第 11,006–11,065 位）。

[输入文件](examples/) · [绘图源码](tools/make-readme-plots.R) · [数据制备](data-raw/) · [数据来源与归属](website/ASSET-SOURCES.md)

<a id="get-started"></a>
## 开始使用

<a id="installation"></a>
### 安装

这些示例需要 R 4.1.0 或更高版本，以及 ggplot2 4.0.0 或更高版本。从 GitHub 安装 v0.50.0-beta.1 标签后，开启新的 R 会话。R 报告的数字包版本为 0.49.9001。

```r
install.packages("remotes")
remotes::install_github("DangJem/ggchord", ref = "v0.50.0-beta.1", upgrade = "never")
```

如果已经下载了这个分支，在仓库根目录运行 `remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)` 即可。在新会话中用 `packageVersion("ggchord")` 核对版本。

<a id="quick-start"></a>
### 绘制第一张图

序列 A 长 100 bp，B 长 80 bp。第一张表记录两条序列的全长。第二张表只有一条记录，表示 A 的第 20–40 位与 B 的第 30–50 位匹配。

```r
library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40, saccver = "B", sstart = 30, send = 50)

comparison <- ggchord(reference) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit) +
  geom_seq_label() +
  coord_chord()
comparison
```

<a href="man/figures/readme-first-plot.png"><img src="man/figures/readme-first-plot.png" alt="A、B 两支序列箭头围成两段圆弧，一条连带把 A 的第 20–40 位与 B 的第 30–50 位相连。" width="540"></a>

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
