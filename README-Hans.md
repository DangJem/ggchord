<!-- Generated from website/readme-template.md and website/readme-text.json. -->
<p align="center">
  <img src="man/figures/logo.png" alt="ggchord" width="280">
</p>

🌐 **切换语言** · [English](README.md) · [现代汉语](README-Hans.md)

# ggchord

ggchord 是基于 ggplot2 的 R 语言基因组与序列可视化包，用同一套分层语法绘制多序列共线性、环形质粒图谱、比对点阵、残基网格以及跨尺度联动的多面板图形。

> [!IMPORTANT]
> **当前处于 API 全面重构期。** 本分支（`v0.50.0-beta.2`，`DESCRIPTION` 版本号 `0.49.9002`）正在面向 `v0.50.0` 进行彻底重写。**本阶段完全不考虑向后兼容、兼容包装、弃用过渡期或版本迁移支持**——无论是相对 `v0.29.0` 及更早版本，还是 `v0.50.0` 正式发布前的各开发快照之间，函数接口、默认参数与数据契约都可能直接变更而不设缓冲。如果现有脚本仍依赖旧版 API，请固定使用 GitHub 正式版 **[v0.29.0](https://github.com/DangJem/ggchord/releases/tag/v0.29.0)**。试用当前开发版时，请确保安装的源码、文档与示例来自同一提交。

[快速上手](#quick-start) · [离线教程](vignettes/ggchord_guide_hans.Rmd) · [项目网站](https://dangjem.github.io/ggchord/)

<a id="modules"></a>
## 支持的视图

| 类别 | 主要用途 | 坐标系 |
| --- | --- | --- |
| [I · 多序列共线性](#multi-sequence) | 比较多个基因组间的同源区块、基因顺序与链方向。 | `coord_chord()` · `coord_collinear()` · `coord_spokes()` · `coord_sankey()` |
| [II · 环形图谱](#circular-maps) | 在单环或同心多环上绘制基因、引物、酶切位点与定量轨带。 | `coord_circular()` |
| [III · 比对点阵图](#alignment) | 展示双序列局部比对、倒位及 k-mer 重复结构。 | `coord_dotplot()` |
| [IV · 序列与比对网格](#sequence-grid) | 绘制含空位的核酸或蛋白比对矩阵、共识行、序列标识（Logo）与配对弧线。 | `coord_grid()` |
| [V · 多视图组合](#composition) | 将总览与局部放大面板组合排版，并按真实序列区间跨面板连接。 | `ggchord_fusion()` |

<a id="examples"></a>
## 真实数据示例

<a id="multi-sequence"></a>
### I · 多序列共线性

<table>
  <tr>
    <td width="50%"><strong>Chord 弦图 · 四基因组总览</strong><br><a href="man/figures/readme/showcasechord.png"><img src="man/figures/readme/showcasechord.png" alt="四条基因组的弦图示例，展示带标签的基因箭头与比对连带" width="460"></a><br>四条参考基因组排成环形，外侧为带链向的基因箭头，内部连带按 BLAST 比对一致性着色。</td>
    <td width="50%"><strong>Collinear 共线性图 · 平行排列与基因顺序</strong><br><a href="man/figures/readme/showcasecollinear.png"><img src="man/figures/readme/showcasecollinear.png" alt="四条基因组的共线性图示例，展示分链基因与跨行比对连带" width="460"></a><br>多条序列按统一碱基比例尺平行排布，便于直接对照保守基因顺序与倒位。</td>
  </tr>
</table>

<table>
  <tr>
    <td width="50%"><strong>Spokes 辐条图 · 放射状排布</strong><br><a href="man/figures/readme/flagradial.png"><img src="man/figures/readme/flagradial.png" alt="四条基因组的辐条图示例，展示放射状共线性连带" width="460"></a><br>每条参考序列沿直线放射展开，为密集的跨基因组比对连带留出更充裕的角度空间。</td>
    <td width="50%"><strong>Sankey 双列图 · 镜像查询与目标列</strong><br><a href="man/figures/readme/flagsankey.png"><img src="man/figures/readme/flagsankey.png" alt="四条基因组的双列图示例，展示镜像查询列与目标列之间的比对连带" width="460"></a><br>每条参考在左右两列镜像出现，便于按方向清晰阅读查询端到目标端的比对关系。</td>
  </tr>
</table>

<a id="circular-maps"></a>
### II · 环形图谱

<table>
  <tr>
    <td width="50%"><strong>单环圆图 · pETDuet-1 质粒图谱</strong><br><a href="man/figures/readme/completeduet.png"><img src="man/figures/readme/completeduet.png" alt="pETDuet-1 单环质粒图谱，含基因特征、引物与酶切位点标注" width="460"></a><br>单条环形载体上的基因、方向引物与 58 个限制性酶切位点，共享切点的酶标自动合并引出。</td>
    <td width="50%"><strong>多环圆图 · 三质粒同心比较</strong><br><a href="man/figures/readme/flagrings.png"><img src="man/figures/readme/flagrings.png" alt="三层同心质粒圆图，含外圈 GC% 轨带与保守元件比对连带" width="460"></a><br>pUC19、pBluescript II SK(+) 与 pcDNA3.1(+) 组成三层同心环，外圈叠加 GC% 轨带，连带标出保守元件及倒位的 f1 复制起点。</td>
  </tr>
</table>

<a id="alignment"></a>
### III · 比对点阵图

<a href="man/figures/readme/flagdotplot.png"><img src="man/figures/readme/flagdotplot.png" alt="四乘四序列比对点阵图，叠加 9-mer 分箱匹配密度与局部比对线段" width="520"></a>

四条参考序列的 4 × 4 比对矩阵：背景散点按 1 kb × 1 kb 网格统计全部 952,368 对正向 9-mer 精确匹配密度，前景线段展示 78 条局部比对（颜色表示一致性，线宽表示长度）。

<a id="sequence-grid"></a>
### IV · 序列与比对网格

<a href="man/figures/readme/flaggrid.png"><img src="man/figures/readme/flaggrid.png" alt="查尔酮合酶蛋白序列比对网格图，含序列标识、保守性柱状轨与催化位点标注" width="560"></a>

八条植物查尔酮合酶（CHS）蛋白比对（第 306–365 列），结合生化配色矩阵、4.3-bit 序列标识（Logo）、香农保守性柱状轨与催化活性位点标注。

<a id="composition"></a>
### V · 多视图组合

<a href="man/figures/readme/flagfusion.png"><img src="man/figures/readme/flagfusion.png" alt="六面板多视图组合图，将全基因组总览桥接到局部基因窗口与 60 bp 编码序列详图" width="560"></a>

六面板联动组合：上方呈现弦图（A）、横向双列图（B）与辐条图（C），中部共线性总览（D）通过真实区间连线桥接到局部基因窗口（E），再放大至 OQ646790.1 某条 CDS 的前 60 bp（F，11,006–11,065 bp）。

[输入文件](examples/) · [绘图源码](tools/make-readme-plots.R) · [数据制备](data-raw/) · [数据来源与归属](website/ASSET-SOURCES.md)

<a id="get-started"></a>
## 开始使用

<a id="installation"></a>
### 安装

克隆本仓库（或下载对应提交的源码压缩包），在包含 `DESCRIPTION` 的目录启动 R 后本地安装：

```r
install.packages("remotes")
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
```

安装完成后，建议在新 R 会话中运行 `packageVersion("ggchord")` 核对版本；历史正式版见 [GitHub Releases](https://github.com/DangJem/ggchord/releases)。

<a id="quick-start"></a>
### 快速上手

用一张表记录序列长度，另一张表记录区段匹配，再像常规 ggplot2 一样用 `+` 叠加图层：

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

<a href="man/figures/readme/readme-first-plot.png"><img src="man/figures/readme/readme-first-plot.png" alt="A、B 两条序列弧线之间由一条比对连带连接 A 的 20–40 bp 与 B 的 30–50 bp" width="540"></a>

只需把 `coord_chord()` 替换为 `coord_collinear()`、`coord_spokes()` 或 `coord_sankey()`，就能用同一份数据切换不同坐标系。

<a id="output"></a>
### 预览与保存

用 `view_ggchord()` 按最终导出尺寸预览，确保文字排布和标签避让与 `ggsave()` 输出一致：

```r
view_ggchord(comparison, width = 7, height = 5, units = "in")
library(ggplot2)
ggsave("ggchord.png", comparison, width = 7, height = 5, units = "in", dpi = 144)
```

<a id="design-inspiration"></a>
## 设计借鉴

`ggchord` 借鉴了 R 与生物信息可视化生态中的许多成熟思路，同时保持独立实现的分层绘图引擎：

- **分层语法与多表基因组模型：** [ggplot2](https://ggplot2.tidyverse.org/) 奠定了 `aes()` / `geom_*()` / `scale_*()` / `coord_*()` / `theme()` 的职责划分；[gggenomes](https://thackl.github.io/gggenomes/) 启发了独立多表组织方式、双端字段命名（`seq_id` / `seq_id2`）、窗口聚焦、特征分道以及局部序列翻转。外部比对格式（如 [BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/) 表格输出）由专用读取器解析为规范表，绘图过程本身不执行比对。
- **环形与线性共线性视图：** [Circos](https://circos.ca/) 与 [circlize](https://jokergoo.github.io/circlize_book/book/) 为环形扇区、比对连带和同心轨道的信息层级提供了参照；在线性基因簇与共线性表达方面，主要参考了 [clinker](https://github.com/gamcil/clinker)、[gggenes](https://wilkox.org/gggenes/) 与 [genoPlotR](https://genoplotr.r-forge.r-project.org/) 对方向箭头和同源区段的处理。
- **注释避让与按尺寸预览：** [DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer) 与 [ggrepel](https://ggrepel.slowkow.com/reference/geom_text_repel.html) 为特征排道和基于文字框尺寸的标签避让提供了参考；单序列质粒圆图也吸收了分子生物学图形编辑工具在密集注释下的版面层级经验。按目标导出尺寸先行预览再交给 `ggsave()` 保存的工作流则借鉴自 [ggview](https://github.com/idmn/ggview)。
- **残基网格与多面板组合：** [ggmsa](https://bioconductor.org/packages/ggmsa/) 与 [ggseqlogo](https://omarwagih.github.io/ggseqlogo/) 启发了紧凑字符比对格与序列标识（Logo）的实现，所参考的残基化学配色及上游许可均记录在 [inst/NOTICE](inst/NOTICE)。[patchwork](https://patchwork.data-imaginist.com/) 与 [ggmagnify](https://hughjonesd.github.io/ggmagnify/) 为多面板排布和总览—局部放大提供了视觉参照，`ggchord_fusion()` 在此基础上进一步按真实序列区间建立跨面板连接。

[问题反馈](https://github.com/DangJem/ggchord/issues) · [MIT 许可证](LICENSE.md)
