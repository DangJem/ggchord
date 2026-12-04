## 设计借鉴

**从输入表到图层。** ggchord 建立在 ggplot2 的分层绘图语法上。序列表给出参考范围，观测表给出某一层要画的记录，坐标系决定这一层画在哪里。区间及链向字段沿用 BLAST 区分查询端和目标端的命名。gggenomes 的多表设计则启发了另一项选择：在截取、翻转或对齐一段序列时，让序列、特征与连接仍能互相对应。[ggplot2](https://ggplot2.tidyverse.org/) · [BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/) · [gggenomes](https://thackl.github.io/gggenomes/)

**比较完整基因组与基因顺序。** 环图用扇区放置序列、用连接带追踪两端区间，这一读图方式借鉴了 Circos。项目也参考了 circlize 如何安排同心轨道，以及 trackViewer 如何展示定量信号。在线性视图里，clinker 展示了怎样用箭头和连接让人认出保守的基因顺序。gggenes 和 genoPlotR 则为箭头方向、区段对齐及共用基因组标尺提供了对照。[Circos](https://circos.ca/) · [circlize](https://jokergoo.github.io/circlize_book/book/) · [trackViewer](https://bioconductor.org/packages/trackViewer/) · [clinker](https://github.com/gamcil/clinker) · [gggenes](https://wilkox.org/gggenes/) · [genoPlotR](https://genoplotr.r-forge.r-project.org/)

**让短特征也看得清。** 早期的注释放置参考了 DNA Features Viewer。后续排版审计比较了 CGView.js 怎样沿圆周安排相邻标签，以及 ggrepel 怎样把文字的实际尺寸纳入避让。在 ggchord 中，移到圈外的标签仍通过引线指回原来的区间。按最终导出尺寸预览图形的工作方式借鉴了 ggview。[DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer) · [CGView.js](https://js.cgview.ca/) · [ggrepel](https://ggrepel.slowkow.com/reference/geom_text_repel.html) · [ggview](https://github.com/idmn/ggview)

**从总览找到局部。** 早期 Fusion 方案研究了 patchwork 的面板命名、布局与共用图例，也比较了 aplot 对齐相邻图的方式。ggmagnify 为怎样在总览中指明放大区域提供了视觉参考。Fusion 根据序列标识、来源区间以及它出现在哪个面板中，分别确定连接线的两个端点。[patchwork](https://patchwork.data-imaginist.com/articles/guides/layout.html) · [aplot](https://yulab-smu.top/aplot/) · [ggmagnify](https://hughjonesd.github.io/ggmagnify/)

**逐列读出字母。** 紧凑的字符比对格参考了 ggmsa。核苷酸和氨基酸的化学性质配色沿用了 ggmsa 的部分色值，包内保留了署名及许可说明。在研究比对结果的表达方式时，项目也考察了 ggseqalign 的成对比对和 ggseqlogo 对每列字符分布的概括，并将 Jalview 与 ESPript 列为比对注释的延伸参考。[ggmsa](https://bioconductor.org/packages/ggmsa/) · [配色来源与署名](../inst/NOTICE) · [ggseqalign](https://bioconductor.org/packages/ggseqalign/) · [ggseqlogo](https://omarwagih.github.io/ggseqlogo/) · [Jalview](https://www.jalview.org/) · [ESPript](https://espript.ibcp.fr/ESPript/ESPript/)
