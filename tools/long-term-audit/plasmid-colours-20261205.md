# 质粒特征名称与色板核对

2026-12-05，v0.50.0 开发分支。对照软件说明、ggchord 实际收录的注释以及参考页输出。

## 注释名从哪里来

SnapGene 的 DNA/RNA 标准类型采用 GenBank 和 INSDC 的名称，蛋白质有自己的标准类型。标准类型可以修改默认色，文件中已有注释仍可保有原色。自 6.0 起，用户还可以增加自定义类型并为其指定颜色。因此某一个数据集里的类型数和颜色数都不能代表软件支持的总数。[标准类型与默认色](https://support.snapgene.com/hc/en-us/articles/10383975167636-Standard-Feature-Types-in-SnapGene) · [自定义类型](https://support.snapgene.com/hc/en-us/articles/10383943128084-Create-Custom-Feature-Types)

INSDC 的 feature key 和 qualifier 分别描述记录的类别与属性。以图上标着的基因名为例，多条不同名称的注释都可能属于同一个 `CDS` 类型。Geneious 同样可以按注释类型显示颜色，或采用独立注释记录的颜色。ggchord 的取色可以对应这两种任务。[INSDC 特征表与类型索引](https://www.insdc.org/submitting-standards/feature-table/) · [Geneious 注释显示](https://manual.geneious.com/en/latest/Annotations.html)

## ggchord 收录了哪些类型

下表列出随包活动特征库实际出现的全部 27 种拼写。分组仅为阅读方便。

| 图上描述的内容 | 来源表中的类型 |
| --- | --- |
| 基因、编码区和肽 | `gene`、`CDS`、`sig_peptide`、`propeptide` |
| 转录本结构与 RNA | `5'UTR`、`3'UTR`、`exon`、`intron`、`misc_RNA`、`ncRNA`、`tRNA` |
| 调控、结合与信号 | `promoter`、`enhancer`、`regulatory`、`terminator`、`protein_bind`、`primer_bind`、`RBS`、`polyA_signal`、`misc_signal` |
| 起点、重复及其他区域 | `rep_origin`、`oriT`、`LTR`、`repeat_region`、`mobile_element`、`misc_recomb`、`misc_feature` |

还分别核对了参考注释表的 14 种、历史特征表的 26 种类型。三张表有重合，历史表另含 `polyA_site`。原字典的 28 项使用 12 个不同颜色，活动库有 12 种类型缺少固定条目。现有 50 个小写键共用 30 个预设色。相同含义的多种拼法可共用颜色，例如 `5'utr` 和 `five_prime_utr`。原来 28 项的色值均保留，可在网站的质粒色板示例中查看全部色样。

## 哪个接口给哪种数据取色

- `pal_plasmid()` 列出小写字典。`pal_feature_type(types)` 接受实际数据中的大小写，返回向量保留原拼写。例如传入 `CDS` 与 `cds` 可得到两个同色的命名结果。
- `find_common_features()` 输出的 `type` 可直接交给 `scale_fill_feature_type()`。需要复现每条记录保存的原色时，可映射 `feature_color` 并使用 identity 色标。未知的自定义类型按名称生成稳定的颜色，筛选或排序不会导致其改色。
- `pal_ggchord(n)` 和 `pal_sequence()` 面向一般类别。`pal_strand()`、`pal_residue()`、`pal_pident()`、`pal_link_pident()` 与 `pal_signal()` 各自对应链、字母、比对一致性或连续信号。连续色带的节点数描述渐变，与分类色板的容量含义不同。

通用分类色板的前八种采用既有离散方案；更大集合先使用 HCL 色相环，出现量化重色时，再加入明度和彩度差异。之前请求 500 类只能得到 479 个不同色值。修改后实测 8、9、100、360、500、1,000 和 5,000 类，返回的不同 RGB 数均等于请求数。六位 RGB 的理论上限是 16,777,216，超过会立即给出明确错误。实际读图时，读者能稳定辨认的类别远少于这个数字。几十个以上的类别可配合标签或分面，用颜色表达上一级分组。
