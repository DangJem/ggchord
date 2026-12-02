# 质粒图的特征类型与配色核查

2026-12-02，ggchord v0.50.0 开发分支。逐类对照表共有 87 个不同名称，覆盖 INSDC v11.4 附录 II 的全部 52 个核酸键、在官方管理器两张截图中可读的全部 29 个类型、GenPept 的蛋白键示例、随包特征库中的全部 27 个类型、13 张图的全部 14 个类型以及 ggchord 的全部 28 个预置名称。不同集合存在交集。表中保留了证据来源的区别。[下载逐类颜色与覆盖表](feature-colours-20261202.tsv)

## SnapGene 有哪些不同层次的颜色

| 对象 | 决定颜色的依据 | 核查边界 |
| --- | --- | --- |
| 软件内置标准类型 | 类型管理器按 `All`、`DNA, RNA`、`Protein` 标记适用范围，各类型有默认色。修改默认色影响此后新增的特征。 | 可在 `Features → Manage Feature Types → Standard Feature Types` 查看当前安装的完整清单。官方网页没有在正文逐项公布整套出厂 RGB 值。[标准类型说明](https://support.snapgene.com/hc/en-us/articles/10383975167636-Standard-Feature-Types-in-SnapGene) |
| 自定义类型 | SnapGene 6.0 起，使用者可增加类型并选择默认色，也可导入其他使用者的 CSV。 | 类名及颜色集合可以继续增长。[自定义类型](https://support.snapgene.com/hc/en-us/articles/10383943128084-Create-Custom-Feature-Types) · [自定义类型 CSV](https://support.snapgene.com/hc/en-us/articles/10383958339476-Share-Custom-Feature-Types-via-a-Delimited-List-File) |
| 已有文件中的特征及分段 | 文件保存已有特征的颜色。SnapGene 扩展的 GenBank/GenPept 可在 `/note` 记录 `#RRGGBB`，线式外观有独立标志，多段特征可逐段指定颜色。 | 单一类型可以出现多种颜色，一个特征也可以有多种分段颜色。没有颜色信息的 GenBank 文件在 SnapGene 7.1 起可用类型默认色载入。[扩展格式](https://support.snapgene.com/hc/en-us/articles/10242682237588-What-is-Genbank-SnapGene-Format) · [7.1 发布说明](https://www.snapgene.com/updates/snapgene-7-1-0-release-notes) |
| Common Features 库 | 已命名的标准或自定义常用特征有自己的类型、颜色、分段与显示设置。 | 某一库版本的颜色频数描述该版本的记录，不能推断软件的出厂类型色。[常用特征设置](https://support.snapgene.com/hc/en-us/articles/10383924910612-Edit-Common-Features) |

## 核酸、蛋白和历史名称

SnapGene 官方将核酸标准类型关联到 INSDC／GenBank，将蛋白类型关联到 GenBank Protein。INSDC v11.4（2026 年 4 月）附录 II 当前列出 52 个核酸键。ggchord 预设仅精确命中其中 9 个，其余 43 个按名称稳定着色。INSDC 的 `regulatory` 接替了 `promoter`、`RBS`、`terminator` 等 12 个旧键，具体功能现在可记录在 `/regulatory_class`。旧文件和 SnapGene 管理器仍可能出现旧键。若直接按 `type` 作图，同属 `regulatory` 的行使用同色。若要区分各亚类，可将表中的亚类字段映射给 `fill` 并指定具名手动标度。[INSDC 附录 II 及 regulatory 定义](https://www.insdc.org/submitting-standards/feature-table/#7.2) · [SnapGene 标准类型](https://support.snapgene.com/hc/en-us/articles/10383975167636-Standard-Feature-Types-in-SnapGene)

表中另列 GenPept 的 `Protein`、`Region`、`Site`、`Bond`、`SecStr`、`NonStdRes`、`Het`。举例而言，`Bond` 和 `Het` 在厂商截图的适用范围为 `Protein`，`CDS`、`gene`、`mat_peptide`、`misc_feature`、`proprotein`、`sig_peptide`、`source`、`transit_peptide`、`unsure`、`variation` 显示为 `All`。SnapGene 截图的 `proprotein` 与当前 INSDC 附录的 `propeptide` 是不同拼写，表中分别保留。用户当前安装版本的全套蛋白菜单及其出厂 RGB 尚无逐项公开证据。[NCBI 类型实现](https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/SeqFeatData_8cpp_source.html) · [SnapGene 蛋白 Bond 类型](https://support.snapgene.com/hc/en-us/articles/11011672299540-Add-an-Intramolecular-Bond-to-a-Protein-Sequence)

官方类型管理器的两张 PNG 共显示 29 个不同名称。表中 `ui_swatch_rgb` 取色块中心的原始图片像素，两图中重复出现的类型均复核一致。屏幕色彩管理可能影响数值，也可能与原始库记录色有细微差异。几个肉眼即可区分的例子是 `gene` 和 `enhancer` 均为灰色，`CDS` 为紫红，`exon` 为蓝灰，`source` 为白，`Het` 为紫色。ggchord 预置把 `gene` 与 `CDS` 同设紫红、把 `enhancer` 设为白色。应用程序目录未发现可核对的本机 SnapGene 安装，表内未证实的界面颜色留空。[按类型排序的官方 PNG](https://support.snapgene.com/hc/article_attachments/52437138891412) · [按序列种类排序的官方 PNG](https://support.snapgene.com/hc/article_attachments/52437138894356)

## ggchord 的实际配色

`theme_ggchord_plasmid()` 决定暖白背景 `#FFFCF5`、深色序列轴、刻度、文字和图例位置。`layout_annotations(scenario = "plasmid")` 决定密集注释和圈外布局。类别颜色由 `aes()` 配合标度控制。使用者的显式标度优先。普通 `aes(fill = type)` 使用当前绘图标度，要选择 ggchord 的质粒类型配色，可加 `scale_fill_feature_type()` 或等效的 `scale_fill_plasmid()`。`scales_ggchord()` 可为可识别的原生映射选择相应标度。

| `pal_plasmid()` 的 RGB | 精确匹配的名称 |
| --- | --- |
| `#993366` | `CDS`, `gene` |
| `#CCFFCC` | `resistance_gene`, `selection_marker` |
| `#05FD14` | `reporter` |
| `#CC99B2` | `peptide`, `tag` |
| `#FFFFFF` | `promoter`, `terminator`, `enhancer` |
| `#FFFF00` | `rep_origin`, `replication_origin`, `ori`, `origin` |
| `#A020F0` | `primer_bind`, `primer` |
| `#31849B` | `protein_bind`, `binding_site`, `operator` |
| `#A6ACB3` | `RBS`, `polyA_signal`, `poly_a_signal`, `regulatory`, `misc_feature` |
| `#FFE4C4` | `LTR`, `repeat_region` |
| `#00CCFF` | `misc_RNA` |
| `#99CCFF` | `MCS` |

`pal_feature_type()` 对大小写敏感。表外名称依据 UTF-8 码点生成 360 个可能的色相，再转为 HCL 颜色。增删其他类型或改变行序均不会改变已有名称的颜色。两个不同名称可能碰巧同色，例如 `intron` 与 `V_segment` 在当前算法中都得到 `#00A9A2`。缺失类型在标度中走 `na.value`。需要区分特定类别时可使用 `scale_fill_manual(values = ...)`。

```r
library(ggplot2)
library(ggchord)

sequences <- data.frame(accver = "example", length = 1000, topology = "circular")
features <- data.frame(
  accver = "example", start = c(50, 550), end = c(300, 780),
  type = c("gene", "gene"), feature_color = c("#4477AA", "#EE6677")
)

p <- ggchord(sequences) + coord_circular() + theme_ggchord_plasmid()
p + geom_feature(aes(fill = type), data = features) + scale_fill_feature_type()
p + geom_feature(aes(fill = feature_color), data = features) + scale_fill_identity()
```

13 图用随包的 `inst/examples/plasmid-map.R`。配方优先用每条记录的 `feature_color`，缺值按 `type` 调用 `pal_feature_type()`，两者都缺失时用 `#B8BDC3`，最后统一用 `scale_fill_identity()`。给普通表添加 `feature_color` 并不会使所有几何层自动读取它，绘图者可选择映射。GenBank 读取器保留原文件的限定词，逐行填色需要已解析的颜色列。类型标度按源类型键工作，不会从名字猜测某条 `CDS` 的展示角色。[随包配方](../../inst/examples/plasmid-map.R) · [GenBank 读取器](../../R/data-genbank.R)

## 源文件逐类实测

随包 Common Features 8.2.3 快照有 1,454 个命名特征、27 种 `type`、1,930 个标准分段及 40 个 gap 分段。标准分段有 54 种明确的 RGB 色，以及 37 段 `noColor`。这 27 种类型有 15 种精确匹配 `pal_plasmid()`。例如，817 个 `CDS` 的标准分段出现 26 种 RGB；221 个 `promoter` 的标准分段出现 13 种 RGB。13 张地图原文件则有 201 个特征、218 个分段、14 类，其中 13 类命中预设。56 个 `CDS` 的 65 个分段实际用了 6 种颜色。这些数字说明，按文件着色才能保留同类条目间的显示差异。[数据整理来源](../../data-raw/generate_common_feature_database.R) · [逐类颜色与频数](feature-colours-20261202.tsv)

逐类表中的 `insdc_11_4` 表示该名称精确出现在当前核酸键参考中。`insdc_regulatory_predecessor` 记录 `regulatory` 定义列出的 12 个旧键。`genpept_key_example` 记录本次对照的蛋白键。`ui_swatch_applies_to` 和 `ui_swatch_rgb` 记录官方截图可见的适用种类及色样。`ggchord_colour_rule` 和 `ggchord_rgb` 给出包本次实际返回的颜色。`library_*` 和 `maps_*` 分别来自库和地图，颜色频数按标准分段计，原值 `noColor` 单独统计。所有统计仅使用类型、颜色、分段标识和行数。

## 本轮性能验证

外置标注底色的增亮和特征文字的对比色按批次出现的不同颜色各计算一次，再按原行序还原。与修改前 `c3ccaf2b` 的函数逐值比较，空输入、单色、带透明度颜色、缺失值、无效颜色、因子、具名输入、160 个不同色及全部库分段色保持完全一致。使用相同设备实际输出 pUC19 概览，576 × 480 个像素逐个一致。

在本机 R 4.6.0、ggplot2 4.0.3、Apple Silicon 上，12 种颜色重复出现 60 次，交替运行五组取每次调用的中位数。标签底色约 2.9 → 0.5 ms，对比色约 0.4 → 0.1 ms。相同 12 色组成 1,454 行时，标签底色约 68.5 → 0.5 ms。这些数字衡量颜色运算，整张图还需要区间分道、文字排版和设备绘制。
