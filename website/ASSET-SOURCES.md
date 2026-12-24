# 视觉资产与模板来源 / Asset and template sources

| 资产 / Asset | 来源与许可 / Source and license |
| --- | --- |
| `man/figures/logo.png`、`website/assets/logo.webp` | 用户提供的 ggchord 新版原画《萬序歸弦圖》（2026-12-24），按本项目用途使用，保留作者权利；1024 × 1024 原分辨率，RGBA 逐像素一致。User-provided updated ggchord artwork (2026-12-24); author rights retained; 1024 × 1024 full-resolution lossless encodings. |
| `website/assets/diagrams/diagram-*.png` | 本项目原创科研风格双语概念示意图（英语原版与现代汉语 `*-zh.png` 译版：`diagram-multiscale-bridge`、`diagram-honest-coordinates`、`diagram-coordinate-atlas`、`diagram-evolution-roadmap`），随本包 MIT 协议分发。Original project-authored bilingual scientific conceptual diagrams (English and Modern Chinese `*-zh.png` editions) distributed under the package MIT license. |
| `website/assets/favicon.png` | 原画的 64 × 64 显式缩略图；不作为无损原图替代。Explicit thumbnail of the artwork. |
| `man/figures/logo.svg` | 首轮本仓库制作的补充图形，不替代用户原画。Supplementary repository-created design study. |
| 文档数据图 / Documentation plots | 工具书和案例图由 `website/examples/` 中的 R 脚本实绘，首页预览由 `tools/render-site-flagships.R` 生成。随包数据的原始来源和筛选记录见 `data-raw/website-data-sources.tsv` 与 `data-raw/flagship-data-sources.tsv`。Handbook and case figures are rendered from the R scripts under `website/examples/`. Homepage previews use `tools/render-site-flagships.R`. The two source tables under `data-raw/` record the bundled data and selection rules. |
| pkgdown 模板与脚本 / templates and scripts | [r-lib/pkgdown](https://github.com/r-lib/pkgdown)，[MIT](https://github.com/r-lib/pkgdown/blob/main/LICENSE.md)；生成物保留页脚来源。Footer attribution is retained. |
| Bootstrap | [Bootstrap](https://getbootstrap.com/docs/5.3/about/license/)，MIT；由 bslib/pkgdown 本地复制，保留依赖中的许可头。Copied locally with dependency license notices. |
| jQuery | [jQuery](https://jquery.org/license/)，MIT；由 pkgdown 提供，保留源码许可头。Bundled by pkgdown with its license notice. |
| Font Awesome Free | [Font Awesome Free](https://fontawesome.com/license/free)：图标 CC BY 4.0、字体 SIL OFL 1.1、代码 MIT；由 pkgdown 本地依赖提供，保留许可文件。Icons CC BY 4.0, fonts SIL OFL 1.1, code MIT; dependency notices retained. |

The homepage circular preview uses the complete pETDuet-1 figure at its original size of 11 × 9 inches and links to its runnable case. Six README figures use the complete website examples. The README circular map uses the dense pETDuet-1 table (139 enzyme observations). The catalogue entry for the same reference uses 58 observations. The selection rules are recorded in `data-raw/generate_flagship_data.R`.

首页圆图以 11 × 9 英寸的原始尺寸呈现 pETDuet-1 完整案例，点开可读该图的绘制代码。README 中六张图复用网站完整案例。README 的 pETDuet-1 密集圆图使用 139 条酶记录，图集中同一质粒使用 58 条。数据选择规则见 `data-raw/generate_flagship_data.R`。

### All sixteen dotplot comparisons / 点图的十六次比对

The flagship, homepage and README use the same four-reference matrix. `find_kmer_matches()` enumerates all 952,368 exact forward 9-mer start pairs from the four FASTA sequences. The word layer counts those pairs in 1 kb × 1 kb bins and displays the 56,634 occupied bins. A separate interval layer shows all 78 archived BLASTN HSPs. The preparation script records all four FASTA checksums in `data-raw/flagship-data-sources.tsv`. The matrix uses the cell backgrounds and interval guides from the four-reference figure in Git commit `98084adc`. The 16 cells alternate white (`#FFFFFF`) and pale green (`#F0F6F3`). The matrix surround is ivory (`#FFFCF5`). The identity scale uses `pal_pident()` with proportional bands bounded at 0, 50, 80, 90, 95 and 100%. Separate guides show reported interval length and the count of exact matches per bin.

旗舰图、首页与 README 使用同一个四参考矩阵。`find_kmer_matches()` 枚举四份 FASTA 序列中全部 952,368 对正向 9-mer 精确匹配起点。短词图层按 1 kb × 1 kb 网格计数，绘制其中有匹配的 56,634 格。区间图层单独绘制原样保存的 78 条 BLASTN HSP。制表脚本将四份 FASTA 的校验值记在 `data-raw/flagship-data-sources.tsv`。矩阵沿用 Git 提交 `98084adc` 中四参考图的格子底色与区间图例。16 格交替使用白色（`#FFFFFF`）和浅绿色（`#F0F6F3`），矩阵外使用米白色（`#FFFCF5`）。一致性采用 `pal_pident()`，以 0、50、80、90、95、100% 为界，按百分比跨度绘制色带。独立图例分别展示已报告区间长度与每格精确匹配数。

The dotplot compares the four FASTA records in `examples/fasta/` in both directions and against themselves. `data-raw/prepare-dotplot-alignments.sh` runs BLASTN 2.16.0+ with the megablast task on each ordered pair. The 78 rows of the unfiltered, standard twelve-column output are preserved in `data-raw/dotplot-all-pairs.tsv` (SHA-256 `ecd89c11444011e9ef08c492819a47419fb3075b884919e9e2be6da759ea6d8b`). Each plotted segment keeps its source line. Run `data-raw/generate_flagship_data.R` to rebuild the packaged table. The original six archived comparisons remain the source for the other figures. All 32 archived HSPs reproduce their coordinates, length, identity and score. One MT118296.1 → OQ646790.1 record reports 126 gap openings in the new run and 128 in the archive.

点图对 `examples/fasta/` 的四份 FASTA 分别做正向、反向和自身比对。脚本 `data-raw/prepare-dotplot-alignments.sh` 用 BLASTN 2.16.0+ 的 megablast 模式运行十六个有序组合。标准十二列输出原样保存为 `data-raw/dotplot-all-pairs.tsv`，共 78 条。每条线段可以追溯到这张原表的行号。随包表由 `data-raw/generate_flagship_data.R` 生成。其他图继续使用原来归档的六次比对。归档的 32 条 HSP 在本次重算中的端点、长度、一致性及得分均吻合。MT118296.1 → OQ646790.1 有一条记录的缺口开启数在新输出中为 126，在归档中为 128。

原生模板另带以下浏览器依赖，均保留分发文件中的许可头：

| 依赖 / Dependency | 来源与许可 / Source and license |
| --- | --- |
| Bootstrap TOC | [afeld/bootstrap-toc](https://github.com/afeld/bootstrap-toc)，MIT |
| Headroom.js | [WickyNilliams/headroom.js](https://github.com/WickyNilliams/headroom.js)，MIT |
| clipboard.js | [zenorocha/clipboard.js](https://github.com/zenorocha/clipboard.js)，MIT |
| autocomplete.js | [algolia/autocomplete.js](https://github.com/algolia/autocomplete.js)，MIT；由原生模板分发，不连接托管搜索服务 / Distributed by the template; no hosted search connection |
| Fuse.js | [krisk/Fuse](https://github.com/krisk/Fuse)，本次分发的 v6.4.6 为 Apache-2.0 / Bundled v6.4.6: Apache-2.0 |
| mark.js | [julkue/mark.js](https://github.com/julkue/mark.js)，MIT |

System text fonts are supplied by the reader's device. The documentation adds
language switching, local search, full-size figures and copy controls to the
package template. Examples display their code and results in reading order.
The gggenomes and ggplot2 documentation informed the article structure. The
original data records used on this site are credited below.

网页使用读者设备上的正文字体，在原生包模板上提供语种切换、本地搜索、原图查看和复制功能。
每个示例按阅读顺序展示代码和结果。文章结构借鉴 gggenomes 和 ggplot2 文档的组织方式。
本网站采用的原始数据记录在下文列明来源。

本轮新增格式输入来自 gggenomes 公开 EMALE 教程数据归档（MIT，copyright 2018
Thomas Hackl）与 NCBI GenBank L09137.2；没有复用其图片或绘图代码。具体下载 URL、
归档/member/file SHA256、保留的源行号范围及许可说明在
`examples/format-inputs/sources.json`、`README.md` 和 `GGGENOMES-LICENSE.txt` 中。
这些输入随教学输入包提供，生物学身份和原始比对值不为显示而改写。

Added format inputs reuse real EMALE records from the public gggenomes tutorial
archive (MIT; copyright 2018 Thomas Hackl) and NCBI GenBank L09137.2. No upstream
figure or plotting code is reused. Input provenance, physical line ranges and
license notices ship in `examples/format-inputs/` and the tutorial input bundle.

## v0.16.6 旗舰展示与配色 / Flagship figures and colour system

三张showcase图由当前R代码重新生成，未将用户提供的旧版截图或第三方图片作为输出。
弦图和共线性图使用仓库四条FASTA、266条GFF3 CDS及32条原始BLAST HSP；展示
明确筛为12条较长HSP。当前首页不展示GC，相关计算与轨道仍在轨道专题。复杂质粒图
取随包pETDuet-1、常见特征与参考引物，以及commercial_all/unique_6plus酶切子集。

The three showcase images are generated by current R code, not reused user
screenshots or third-party figures. Chord and collinear examples use the four
repository FASTA records, 266 GFF3 CDS and 32 original BLAST HSPs, with an
explicit 12-HSP display subset. The flagship leaves GC to the dedicated track tutorial. The plasmid uses bundled pETDuet-1, curated features,
reference primers and the commercial_all/unique_6plus restriction subset.

序列类别沿用用户参考图的珊瑚红/深蓝灰/青绿/赭黄关系；正负链为红/蓝，相似度为
蓝绿至黄绿的连续标度，背景为暖白。质粒类别保留本包既有紫红编码区、浅绿抗性基因、
黄色起点、蓝色调控与紫色引物。含义不同的类别不强行共用颜色；相同含义保持统一。
共线性的信息层级参考gggenomes、clinker、gggenes官方示例，没有复制它们的绘图代码。

Sequence categories follow the coral/navy/teal/ochre relationship in the supplied
reference. Strands use red/blue, identity uses a blue-green to lime-yellow scale,
and backgrounds are warm white. Plasmid categories retain the package's plum
coding regions, mint resistance genes, yellow origins, blue regulatory features
and purple primers. Shared meanings keep their colours; unrelated categories
are not assigned a misleading common meaning. Collinear composition references
[gggenomes](https://thackl.github.io/gggenomes/),
[clinker](https://github.com/gamcil/clinker) and
[gggenes](https://wilkox.org/gggenes/) without copying their plotting code.

教学图优先使用包的默认标度和白底，以便读者复现。使用自定义色标或暖白背景的综合图在示例中明确设置这些选项。

Teaching figures favour the default scales and white background for reproducibility. Showcase examples that use a custom scale or warm background set those options explicitly.

本轮补充逐层绘图示例和13个独立质粒参考图。它们均来自当前代码，而不是examples/plasmid中的历史PNG。图库仅在图内适配标签，可隐藏拥挤文字，全部特征几何仍保留。弦图按原始注释顺序四分组抽样并补充负链端部特征，以保留中等密度；方向优化不修改原始链。

Progressive layer examples and13 unique plasmid feature maps are current R outputs, not the historical PNG files in examples/plasmid. Gallery labels fit inside and may hide; feature geometry is retained. Chord features are sampled across annotation order with additional negative-strand endpoints. Orientation optimization changes display only.

GRanges/GInteractions教程结合了[issue #2](https://github.com/DangJem/ggchord/issues/2)的原始需求、当时回复与当前适配器代码；不将仍开放的issue状态当作缺失功能证明，也不将可选依赖跳过计为通过。

## 本地商业来源参考文件 / Local commercial source references

REBASE 原始目录、特征目录工作簿、原始 `.dna` 文件和 外部编辑器对照图仅保留在维护者本地。包和教学网站使用随包运行库、派生序列与 ggchord 生成的图。重建 REBASE 或常见特征目录时，需要在本地恢复生成脚本声明的原始输入。Addgene 引物工作簿单独记录为引物目录来源。

The original REBASE directory, the feature-catalogue workbook, and original `.dna` files and reference images are local maintainer inputs. The package and tutorial site use the bundled runtime catalogue, derived sequences and ggchord-rendered figures. Regenerating the REBASE or common-feature catalogues requires the source inputs declared by their scripts. The Addgene primer workbook is a separate primer catalogue source.

原生蛋白示例保留 gggenomes 公开 EMALE 归档中的 BVI_023A_0009 与
ADZ16414.1 完整蛋白和实际 BLASTp HSP。记录为 296、310 aa，
query/subject 范围为 50–289 与 55–301，一致性 39.6%。
筛选脚本和完整来源摘要位于 data-raw/prepare-protein-inputs.py 与教学输入包的 sources.json。
BLASTn 设计背景由仓库初始源码 bd0e18f9dd1bc539aa0b20b6476b25eb97523c94 的函数说明核实。

## Bundled protein comparisons

Four complete EMALE/Mavirus proteins and six observed pairwise BLASTp comparisons
are regenerated from `examples/protein/` using the two `data-raw/` scripts.
Full identifiers, immutable source hashes, BLASTp version and command are retained
in `examples/protein/sources.json`; no synthetic protein alignments are used.

## v0.16.7 网站视觉资源 / Presentation assets

`website/module-motifs.json` 中的弧线、平行骨架与同心环为本仓库原创 SVG 示意，
用于识别三类课程，不代表分析结果，不复用第三方科研图。网站直接复用现有 Logo
与科研 PNG；不生成多尺寸副本，不裁剪或改图内颜色，来源与许可沿用上述记录。

The three course motifs are original decorative SVG paths, not analysis data.
The website reuses the existing logo and scientific PNGs without resized copies,
cropping or recolouring. Existing provenance and rights remain applicable.

## Fusion composition

`fusionview`/`fusionfour` use the original `examples/format-inputs/emales-pair.paf`,
its declared lengths, and the existing PAF provenance. Two cross-panel HSPs are
selected by length >=900 and pident >=85; the four-panel figure explicitly routes
original rows 3/2/9/1 north/west/south/east. Original HSP endpoints are not changed.
The circular count track counts all 11 query-start observations in explicit 2,000 bp source bins.
Code: `fusiondata` through `fusionfour` in tools/documentation-examples.R;
PNG sizes and source dependencies are recorded in website/assets/plots.csv.
No new third-party code or visual assets were copied.

### Exact word matches in Opuntia / 仙人掌属序列的短词匹配

The short-sequence tutorial runs `website/examples/dotplot-word-matches.R`. The first two records in the bundled Biopython Opuntia alignment, AF191659.1 and AF191658.1, contribute 894 and 896 source bases after gap removal. The plot locates all 3,572 pairs of matching five-letter starts on the recorded forward strands. [Original teaching alignment](https://github.com/biopython/biopython/blob/master/Doc/examples/opuntia.aln)

短序列点图教程使用 `website/examples/dotplot-word-matches.R`。随包 Biopython 仙人掌属比对的前两条记录为 AF191659.1 和 AF191658.1，移除空位后分别有 894 和 896 个来源碱基。图中标出了两条记录正向序列中五字母词完全相同的全部 3,572 对起点。[原始教学比对](https://github.com/biopython/biopython/blob/master/Doc/examples/opuntia.aln)
