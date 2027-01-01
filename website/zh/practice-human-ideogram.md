如何在不引入染色体专用几何母函数的前提下，仅用通用形状预设绘制标准 ISCN Giemsa 染色条带、沙漏形着丝粒缢缩（`acen`）与地标临床基因位点？本 **R1** 实战案例直接基于 UCSC `cytoBandIdeo`（公有领域）绘制六条人类 GRCh38 染色体（`chr1`、`chr6`、`chr7`、`chr11`、`chr17`、`chrX`），实证 ggchord 现有通用形状预设（`block`、对顶 `triangle` 与 `lollipop`）即可干净表达细胞遗传学模式图语法。

{{figure:practice-human-ideogram}}

## GRCh38 Giemsa 条带与地标临床基因位点 {#inputs}

`255` 条 GRCh38 细胞遗传学条带（`gneg`、`gpos25`、`gpos50`、`gpos75`、`gpos100`、`gvar` 与 `acen`）定义了六条染色体的真实物理长度（`57`-`249 Mb`）；十二个经典 RefSeq 位点（`MTHFR`、`PCSK9`、`HLA-A`、`ESR1`、`EGFR`、`CFTR`、`HBB`、`ATM`、`TP53`、`BRCA1`、`DMD`、`F8`）按七类功能分组标注其上。

{{step:practice-human-ideogram:inputs}}

## 用通用形状组合沙漏形着丝粒与棒棒糖位点 {#plot}

普通 Giemsa 条带采用 `geom_feature(shape = "block", position = position_offset(0))`，而每条 `acen` 着丝粒的 `p` 臂（`+`）与 `q` 臂（`-`）半区采用 `geom_feature(shape = "triangle", position = position_offset(0))`，使两尖端在着丝粒中点精准相对形成沙漏形缢缩，并通过 `scale_for(..., layers = c("cytobands", "centromeres"))` 共享同一 Giemsa 图例。染色体上方以 `geom_site(shape = "lollipop")` 与 `geom_site_label()` 标注地标基因，右下角辅以 `50 Mb` 的 `annotation_seq_scalebar()`。

## 复现声明 {#reproduction}

- **复现等级**：`R1`（精确 GRCh38 条带坐标与 Giemsa 染色类别源自 UCSC `cytoBandIdeo`［公有领域］，搭配 GRCh38 RefSeq 地标基因中点坐标）。
- **坐标域**：1-based 闭区间基因组坐标（`domain_type = "cell"`，覆盖六条人类染色体 `83.3`-`248.96 Mb`）。
- **相关指南**：[共线布局](collinear.md)、[特征与形状](feature-shapes.md)与[标度与图例](scale-scope.md)。

## 完整代码与成图 {#complete}

{{example:practice-human-ideogram}}
