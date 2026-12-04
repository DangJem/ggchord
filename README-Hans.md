<!-- Generated from website/readme-template.md and website/readme-text.json. -->
<p align="center">
  <img src="man/figures/logo.png" alt="ggchord" width="280">
</p>

[English](README.md) · [现代汉语](README-Hans.md)

# ggchord：序列、注释与关系

ggchord 可以在不同视图之间追踪同一段基因组区间。在 R 中可以比较序列、在圆图上标注基因、查看局部比对，也可以从总览图找到相应位置的字母。

> [!IMPORTANT]
> 此 README 对应开发中的 v0.50.0 源码。请从当前检出目录安装后运行示例。

[网站](https://dangjem.github.io/ggchord/) · [教程](vignettes/ggchord_guide_hans.Rmd) · [问题反馈](https://github.com/DangJem/ggchord/issues)

<a id="modules"></a>
## 四个绘图模块

| 模块 | 主要用途 | 视图 |
| --- | --- | --- |
| I · 多序列关系 | 比较序列区间、基因顺序与已有连接关系。 | Chord · Collinear · Radial · Sankey |
| II · 单序列圆图 | 在同一条序列上绘制区间、位点和切口，标签可固定放置或避让排布。 | Circular |
| III · HSP 点图 | 在 query 与 subject 双轴上查看比对区间。 | Dotplot |
| IV · 多视图组合 | 用明确的来源区间连接独立图形。 | Fusion |

四种多序列坐标可以用不同方式排列同一批序列区间。单序列圆图使用一条参考，点图则有查询轴和目标轴。Fusion 可以把独立绘制的面板组合到一张图中。传入已比对的字符表时，`ggchord(cells)` 会建立独立的方格面板。

<a id="examples"></a>
## 真实数据综合示例

### I · 多序列关系

<table>
  <tr>
    <td width="50%"><strong>Chord · 四条基因组的关系总览</strong><br><a href="man/figures/showcasechord.png"><img src="man/figures/showcasechord.png" alt="四条基因组的弦图旗舰：基因标签与比对连接带" width="460"></a><br>比较四条基因组参考。基因箭头显示链向，连带按原始比对一致性着色。<br><a href="examples/make_readme_plots.R">完整案例 →</a></td>
    <td width="50%"><strong>Collinear · 顺序、方向与跨行连接</strong><br><a href="man/figures/showcasecollinear.png"><img src="man/figures/showcasecollinear.png" alt="四条基因组的共线性旗舰：分链基因与跨行连接带" width="460"></a><br>同一组源区间使用共同的碱基位置比例，按显式声明的显示方向排列。<br><a href="examples/make_readme_plots.R">完整案例 →</a></td>
  </tr>
</table>

<table>
  <tr>
    <td width="50%"><strong>Radial · 径向辐条上的共线性</strong><br><a href="man/figures/flagradial.png"><img src="man/figures/flagradial.png" alt="从四基因组弦图派生的 Radial 旗舰" width="460"></a><br>同一组观察投影到径向辐条，保留参考身份与源区间端点。<br><a href="examples/make_readme_plots.R">完整案例 →</a></td>
    <td width="50%"><strong>Sankey · 镜像双列中的来源区间</strong><br><a href="man/figures/flagsankey.png"><img src="man/figures/flagsankey.png" alt="从四基因组共线性图派生的 Sankey 旗舰" width="460"></a><br>各参考在查询列和目标列各显示一次，连带颜色沿用其他比较视图的一致性标度。<br><a href="examples/make_readme_plots.R">完整案例 →</a></td>
  </tr>
</table>

### II · 单序列圆图

<a href="man/figures/showcaseplasmid.png"><img src="man/figures/showcaseplasmid.png" alt="pETDuet-1 圆图，含特征、引物和酶切位点标签" width="460"></a>

pETDuet-1 密集图在环内标出特征和引物，在环外标注酶名与切点坐标。

[完整案例](examples/make_readme_plots.R)

### III · HSP 点图

<a href="man/figures/flagdotplot.png"><img src="man/figures/flagdotplot.png" alt="四条参考序列相互比对得到的四乘四局部比对矩阵" width="460"></a>

每条查询序列都与四条目标序列分别比对，包括与自身的比对。每条线段对应一条实际报告的局部比对，颜色表示一致性百分比，线宽表示比对长度。

[完整案例](examples/make_readme_plots.R)

### IV · 多视图组合

<a href="man/figures/flagfusion.png"><img src="man/figures/flagfusion.png" alt="六个面板展示基因组比对、局部窗口及附近一条 CDS 的前 60 个碱基" width="460"></a>

先比较弦图（A）、横向桑基图（B）和径向图（C）。然后在四行共线性总览（D）上找到所选位置，沿引线读到局部基因（E），再看 OQ646790.1 上相应编码序列的前 60 个碱基（F，第 11,006–11,065 位）。

[完整案例](examples/make_readme_plots.R)

上方图例使用的输入、绘图脚本与来源记录见下方链接。
[输入文件](examples/) · [绘图源码](examples/make_readme_plots.R) · [数据制备](data-raw/) · [数据来源与归属](website/ASSET-SOURCES.md)

<a id="get-started"></a>
## 开始使用

<a id="installation"></a>
### 安装

R ≥ 4.1.0 · ggplot2 ≥ 4.0.0

从 [CRAN](https://CRAN.R-project.org/package=ggchord) 安装稳定版：

```r
install.packages("ggchord")
```

在当前检出目录的根目录安装开发版源码。

```r
install.packages("remotes")
remotes::install_local(".", dependencies = NA)
```

下面的第一幅图只需加载 ggchord，数据直接写在代码里。复现上方图库的脚本还用到 dplyr。

<a id="quick-start"></a>
### 绘制第一张图

序列 A 长 100 bp，B 长 80 bp。下面用一条带把 A 的第 20–40 位与 B 的第 30–50 位连接起来。

```r
library(ggchord)

seqs <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40,
                  saccver = "B", sstart = 30, send = 50)

p <- ggchord(seqs) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit) +
  geom_seq_label()

p
```

沿着连接带看两支箭头上的刻度，就能找到刚才写下的两段位置。运行 `p + coord_collinear()`，可以把同一对区间放到两条平行的序列上比较。

<a id="output"></a>
### 预览与保存

按相同的明确宽高预览并保存，让标签按预定成图尺寸排布。

```r
view_ggchord(p, width = 10, height = 8, units = "in")
ggplot2::ggsave("ggchord.png", p, width = 10, height = 8, units = "in", dpi = 144)
```

<a id="design-inspiration"></a>
## 设计借鉴

**从输入表到图层。** ggchord 建立在 ggplot2 的分层绘图语法上。序列表给出参考范围，观测表给出某一层要画的记录，坐标系决定这一层画在哪里。区间及链向字段沿用 BLAST 区分查询端和目标端的命名。gggenomes 的多表设计则启发了另一项选择：在截取、翻转或对齐一段序列时，让序列、特征与连接仍能互相对应。[ggplot2](https://ggplot2.tidyverse.org/) · [BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/) · [gggenomes](https://thackl.github.io/gggenomes/)

**比较完整基因组与基因顺序。** 环图用扇区放置序列、用连接带追踪两端区间，这一读图方式借鉴了 Circos。项目也参考了 circlize 如何安排同心轨道，以及 trackViewer 如何展示定量信号。在线性视图里，clinker 展示了怎样用箭头和连接让人认出保守的基因顺序。gggenes 和 genoPlotR 则为箭头方向、区段对齐及共用基因组标尺提供了对照。[Circos](https://circos.ca/) · [circlize](https://jokergoo.github.io/circlize_book/book/) · [trackViewer](https://bioconductor.org/packages/trackViewer/) · [clinker](https://github.com/gamcil/clinker) · [gggenes](https://wilkox.org/gggenes/) · [genoPlotR](https://genoplotr.r-forge.r-project.org/)

**让短特征也看得清。** 早期的注释放置参考了 DNA Features Viewer。后续排版审计比较了 CGView.js 怎样沿圆周安排相邻标签，以及 ggrepel 怎样把文字的实际尺寸纳入避让。在 ggchord 中，移到圈外的标签仍通过引线指回原来的区间。按最终导出尺寸预览图形的工作方式借鉴了 ggview。[DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer) · [CGView.js](https://js.cgview.ca/) · [ggrepel](https://ggrepel.slowkow.com/reference/geom_text_repel.html) · [ggview](https://github.com/idmn/ggview)

**从总览找到局部。** 早期 Fusion 方案研究了 patchwork 的面板命名、布局与共用图例，也比较了 aplot 对齐相邻图的方式。ggmagnify 为怎样在总览中指明放大区域提供了视觉参考。Fusion 根据序列标识、来源区间以及它出现在哪个面板中，分别确定连接线的两个端点。[patchwork](https://patchwork.data-imaginist.com/articles/guides/layout.html) · [aplot](https://yulab-smu.top/aplot/) · [ggmagnify](https://hughjonesd.github.io/ggmagnify/)

**逐列读出字母。** 紧凑的字符比对格参考了 ggmsa。核苷酸和氨基酸的化学性质配色沿用了 ggmsa 的部分色值，包内保留了署名及许可说明。在研究比对结果的表达方式时，项目也考察了 ggseqalign 的成对比对和 ggseqlogo 对每列字符分布的概括，并将 Jalview 与 ESPript 列为比对注释的延伸参考。[ggmsa](https://bioconductor.org/packages/ggmsa/) · [配色来源与署名](inst/NOTICE) · [ggseqalign](https://bioconductor.org/packages/ggseqalign/) · [ggseqlogo](https://omarwagih.github.io/ggseqlogo/) · [Jalview](https://www.jalview.org/) · [ESPript](https://espript.ibcp.fr/ESPript/ESPript/)

[问题反馈](https://github.com/DangJem/ggchord/issues) · [MIT 许可证](LICENSE)
