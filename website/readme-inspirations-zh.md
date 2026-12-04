## 设计借鉴

**从表格到图层。** ggchord 采用 [ggplot2](https://ggplot2.tidyverse.org/) 的分层绘图语法。序列表给出标尺，观测表提供要画的标记，坐标系决定它们在图上的位置。匹配两端的字段沿用 [BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/) 对查询端和目标端的命名。选取或翻转一段区间时，序列、特征和连接仍需彼此对应，这一设计借鉴了 [gggenomes](https://thackl.github.io/gggenomes/) 的多表结构。

**比较基因组与基因顺序。** [Circos](https://circos.ca/) 展示了怎样用扇区和连带在圆周上呈现区间关系。项目也对照了 [circlize](https://jokergoo.github.io/circlize_book/book/) 的同心轨道布局和 [trackViewer](https://bioconductor.org/packages/trackViewer/) 的定量轨道。在线性视图中，[clinker](https://github.com/gamcil/clinker) 展示了如何用箭头和连接读出保守的基因顺序。[gggenes](https://wilkox.org/gggenes/) 和 [genoPlotR](https://genoplotr.r-forge.r-project.org/) 则为箭头方向、区段对齐和基因组标尺提供了参照。

**让标签容易辨认。** 早期的注释放置借鉴了 [DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer)。后续工作比较了 [CGView.js](https://js.cgview.ca/) 怎样沿圆周排列相邻标签，以及 [ggrepel](https://ggrepel.slowkow.com/reference/geom_text_repel.html) 怎样把文字的实际尺寸纳入避让。按最终导出尺寸预览图形的做法借鉴了 [ggview](https://github.com/idmn/ggview)。

**从总览读到局部。** 早期 Fusion 设计研究了 [patchwork](https://patchwork.data-imaginist.com/articles/guides/layout.html) 的面板命名与共用图例，也比较了 [aplot](https://yulab-smu.top/aplot/) 对齐相邻图的方式。[ggmagnify](https://hughjonesd.github.io/ggmagnify/) 为在总览上指明插图放大了哪个区段提供了视觉参考。Fusion 依据面板、序列及来源区间，确定每条连接线两端的位置。

**逐列阅读字母。** 紧凑的字符比对格借鉴了 [ggmsa](https://bioconductor.org/packages/ggmsa/)。核苷酸和氨基酸的化学性质配色采用了它的部分色值，[包内说明记录了来源与署名](../inst/NOTICE)。设计调研也比较了 [ggseqalign](https://bioconductor.org/packages/ggseqalign/) 的成对比对图和 [ggseqlogo](https://omarwagih.github.io/ggseqlogo/) 对各列字符分布的概括，并将 [Jalview](https://www.jalview.org/) 与 [ESPript](https://espript.ibcp.fr/ESPript/ESPript/) 列为比对注释的延伸参考。
