## 设计借鉴

`ggchord` 借鉴了 R 与生物信息可视化生态中的许多成熟思路，同时保持独立实现的分层绘图引擎：

- **分层语法与多表基因组模型：** [ggplot2](https://ggplot2.tidyverse.org/) 奠定了 `aes()` / `geom_*()` / `scale_*()` / `coord_*()` / `theme()` 的职责划分；[gggenomes](https://thackl.github.io/gggenomes/) 启发了独立多表组织方式、双端字段命名（`seq_id` / `seq_id2`）、窗口聚焦、特征分道以及局部序列翻转。外部比对格式（如 [BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/) 表格输出）由专用读取器解析为规范表，绘图过程本身不执行比对。
- **环形与线性共线性视图：** [Circos](https://circos.ca/) 与 [circlize](https://jokergoo.github.io/circlize_book/book/) 为环形扇区、比对连带和同心轨道的信息层级提供了参照；在线性基因簇与共线性表达方面，主要参考了 [clinker](https://github.com/gamcil/clinker)、[gggenes](https://wilkox.org/gggenes/) 与 [genoPlotR](https://genoplotr.r-forge.r-project.org/) 对方向箭头和同源区段的处理。
- **注释避让与按尺寸预览：** [DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer) 与 [ggrepel](https://ggrepel.slowkow.com/reference/geom_text_repel.html) 为特征排道和基于文字框尺寸的标签避让提供了参考；单序列质粒圆图也吸收了分子生物学图形编辑工具在密集注释下的版面层级经验。按目标导出尺寸先行预览再交给 `ggsave()` 保存的工作流则借鉴自 [ggview](https://github.com/idmn/ggview)。
- **残基网格与多面板组合：** [ggmsa](https://bioconductor.org/packages/ggmsa/) 与 [ggseqlogo](https://omarwagih.github.io/ggseqlogo/) 启发了紧凑字符比对格与序列标识（Logo）的实现，所参考的残基化学配色及上游许可均记录在 [inst/NOTICE](../inst/NOTICE)。[patchwork](https://patchwork.data-imaginist.com/) 与 [ggmagnify](https://hughjonesd.github.io/ggmagnify/) 为多面板排布和总览—局部放大提供了视觉参照，`ggchord_fusion()` 在此基础上进一步按真实序列区间建立跨面板连接。
