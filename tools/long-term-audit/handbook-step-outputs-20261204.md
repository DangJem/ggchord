# 手册示例如何从输入走到图上的一个记号

2026-12-04。对照当前开发版的 64 个正式手册入口及 83 份完整脚本，逐项判断读者在哪里需要观察一次真实的中间状态。对缺少这一步的页面，补上输入、当次 R 输出和对照成图的方法。一般阅读连贯性与章节定位见[此前的逐页走查](website-learning-review-20261204.md)。

## 读者能在哪一步核对自己

* **从来源坐标读八个碱基。** `fusion-characters` 先展示 24 个字母及其来源记录，再打印比对的前三格。位置 11,006、11,007、11,008 分别对应 A、T、G。随后从同一份逐格记录得到横轴为比对列的总览。对原参考取 11,014–11,021，对应短序列第 9–16 列，实际打印 `ATCCAAGG`。完整代码之后是使用来源位置作为横轴的放大图。同一来源记录还可在折行专题中查询，11,018 对应 `CDS [13-24]` 实例的第 13 列。
* **从原始观察判断汇总带能表示什么。** 五条记录经过一致性阈值剩四条，去重后三条，合并后图形会用到的两条区间各自保留成员。可以逐一判断某条记录在哪一步退出。另一个投影例把负链 CDS 的 31–48 和窗口 26–53 分开读，避免混用来源地址与局部位置。
* **在加层前后看同一种视觉编码。** 样式页先画仅按一致性着色的两条连接带，再加入按链方向着色的基因。密集标注示例打印两个获选名称及端点，随后画三项特征，读者能找到保留了形状而隐藏名字的中间特征。两个场景都用完整示例产生的中间对象。
* **按数据读旗舰图。** 六面板案例的三行面板名分别指向一条连接。点图保留的有序配对在真实单元格表中计为 7。放射图的 8 个相邻关系和 4 个跨越关系可以分别跟踪。13 张质粒图选取各自的读图问题；例如边界 1,357 处的合并标签、同名引物的两个不同区间、外置名称与原特征端点各自来自哪张表。

### 实际输出纠正了一处读法

绘制 pCAMBIA1300 的 lacZα、MCS 和 pTRE 的 bidirectional TRE promoter 时，每项记录的 `segment_count` 都是 1，最终绘图用的 `segments` 子表却各有 2 行。`ggchord_common_candidate()` 创建候选匹配时保存当时的区段数。随后 `find_common_features()` 将跨原点的每个区段按参考的末端和起点切开，更新 `segments` 与段序号，同时保留先前的计数。三个特征的输出均直接计算所绘子表的行数。原始记录和随包数据未作修改。见 [候选及过原点的处理](../../R/common-features.R) 与 [旗舰数据构建](../../data-raw/generate_flagship_data.R)。

## 静态发布物与可重复性

* 33 个页面采用了可执行的中间步骤，33 份完整脚本产生 38 项独立输出，其中 32 项打印返回值或表格，6 项绘制中间图。两语版共出现 80 处；标签子集、显示实例分别在两个不同的教学上下文复用。
* 对 33 份脚本从当前 R 源码安装并运行所有阶段。每个例子单独运行，阶段在同一进程、同一环境中顺序求值，随后执行同一源码的最后一段。保存的中间文件、展示代码和之后的完整可复制代码共享源文件。对比改写前的本地站点，33 份最终输出有 32 份逐字节一致。7 张旗舰图和全部 13 张质粒图均在其中。只有字符放大图使用本轮更新的默认字格绘制。
* 用站点的 Pandoc 参数分别生成 33 页英语和汉语 HTML，使用正式站点审计函数核对 40 + 40 处代码顺序、相邻的控制台输出或图片，以及图片路径、像素尺寸和译文图注，全部通过。翻译与源文件检查覆盖 64 个正式页面及 83 份注册脚本。这些检查验证了文档和示例，读者的实际学习效果仍需要用户观察。
* 用 `python3 tools/build-website.py` 构建网站时，同一流程会重算所有步骤，并在 `assets/handbook/step-outputs.json` 中保存累计源码、观察表达式和实际生成文件的 SHA256。修改示例后可先运行 `Rscript --vanilla tools/website/draw-handbook.R . /tmp/ggchord-handbook ID` 单独重放。标记放在完整的 R 表达式之间，`# @step KEY data EXPRESSION` 检查值，`plot` 保存图。在两语页面相同位置使用 `{{step:ID:KEY}}`；用 `{{example:ID}}` 保留完整可复制代码和成品。带图步骤的图注登记在两语示例元数据中。

## 保持单步的 50 份脚本

单次作图时，一份很短的输入和最终输出已经能验证概念。文件导入本身输出表格的示例通常也只需一次打印。下列判定按实际目标和页内前后示例作出，没有使用行数阈值。

* **固定样式、映射或图层的一次可见变化（13）。** `category-fill`、`chord-gene-lanes`、`circular-cut-detail`、`circular-gc-overlay`、`circular-primer-sites`、`fixed-features`、`flex-labels`、`flex-radius`、`flex-strand`、`gc-bars`、`gc-shared-band`、`link-midpoints`、`paired-ribbons`。
* **同一输入下的坐标或布局对照（19）。** `dotplot-flip-axis`、`dotplot-length-filter`、`dotplot-observed-pairs`、`dotplot-pair`、`first-backbones`、`first-chord`、`first-circular`、`first-collinear`、`first-dotplot`、`first-features`、`first-radial`、`first-sankey`、`layout-equal`、`order-orientation`、`puc-backbone`、`views-chord`、`views-collinear`、`views-radial`、`views-sankey`。
* **页面已将输入、输出分成相邻示例，或主要观察在最后一次查询（18）。** `alignment-gaps`、`coverage-facets`、`coverage-pair`、`export-size`、`first-fusion`、`flex-radius-error`、`fusion-panels`、`gff-to-plot`、`guide-four-views`、`inspect-source`、`installed-blast`、`installed-gff`、`installed-members`、`installed-signal`、`prepared-tables`、`reader-reverse-paf`、`start-comparison`、`window-members`。

例如，四布局比较先在一个面板组中用同一匹配勾出四种坐标效果，紧接着分开给出四个坐标的完整可复制代码。文件阅读页先展示输入格式与真实打印结果，之后单独给绘图例。覆盖率专题用三条短区间手数分子和分母，后面的例子已经打印统计阶段的窗口、分母和来源成员；在中间再次打印相同表格会使页面变长。

## 64 个入口的覆盖清单

“单步”指这个页面的目标由相邻的完整示例直接展示。“索引或说明”指通过导航、字段表、阅读线索、历史或 API 专题完成读者任务。每个步骤指向上述实际执行的源脚本，同一脚本可在不同页面被引用。

| 页面 | 完整脚本 | 本页使用的中间结果 |
| --- | --- | --- |
| [ggchord](../../website/en/index.md) | — | 索引或说明 |
| [认识 ggchord](../../website/en/meet-ggchord.md) | — | 索引或说明 |
| [开始使用](../../website/en/installation.md) | `start-comparison` | 单步 |
| [从两条序列骨架开始](../../website/en/chord.md) | `first-backbones`、`first-chord`、`first-features` | 单步 |
| [在弦图骨架上标注基因](../../website/en/chord-features.md) | `chord-gene-lanes`、`first-features` | 单步 |
| [连接位置与区间](../../website/en/multi-sequence-links.md) | `first-chord`、`paired-ribbons`、`link-midpoints` | 单步 |
| [添加标签、颜色与图例](../../website/en/styling.md) | `fixed-features`、`category-fill`、`chord-scoped-colours` | `chord-scoped-colours:ribbons` |
| [调整序列顺序、方向与形状](../../website/en/multi-sequence-layout.md) | `order-orientation`、`layout-equal`、`layout-instances` | `layout-instances:addresses` |
| [共线性图](../../website/en/collinear.md) | `views-collinear`、`first-collinear` | 单步 |
| [径向共线性图](../../website/en/radial-synteny.md) | `views-radial`、`first-radial` | 单步 |
| [双列区间关系图](../../website/en/sankey.md) | `views-sankey`、`first-sankey` | 单步 |
| [比较四种坐标](../../website/en/multi-sequence-views.md) | `guide-four-views`、`views-chord`、`views-collinear`、`views-radial`、`views-sankey` | 单步 |
| [四基因组弦图](../../website/en/case-chord.md) | `case-chord` | `case-chord:anchors` |
| [四基因组共线性图](../../website/en/case-collinear.md) | `case-collinear` | `case-collinear:routes-count` |
| [四基因组径向图](../../website/en/case-radial.md) | `case-radial` | `case-radial:routes-count` |
| [四基因组双列区间图](../../website/en/case-sankey.md) | `case-sankey` | `case-sankey:routes-count` |
| [绘制单序列圆图](../../website/en/circular.md) | `puc-backbone`、`first-circular` | 单步 |
| [圆图特征与跨原点区间](../../website/en/circular-intervals.md) | `first-circular`、`circular-split-origin` | `circular-split-origin:pieces` |
| [引物位点与酶切边界](../../website/en/circular-cuts.md) | `circular-primer-sites`、`circular-cut-detail` | 单步 |
| [特征分道与标签绑定](../../website/en/annotations.md) | `first-circular`、`feature-subset-labels` | `feature-subset-labels:names` |
| [在圆图上添加定量轨道](../../website/en/tracks.md) | `gc-bars`、`gc-shared-band`、`circular-gc-overlay` | 单步 |
| [阅读密集质粒图谱](../../website/en/circular-density.md) | `feature-subset-labels` | `feature-subset-labels:names` |
| [质粒图完整案例](../../website/en/plasmid-catalog.md) | — | 索引或说明 |
| [pSB1C3](../../website/en/plasmid-psb.md) | `map-psb` | `map-psb:check` |
| [pUC19](../../website/en/case-circular.md) | `case-circular` | `case-circular:check` |
| [pBR322](../../website/en/plasmid-pbr.md) | `map-pbr` | `map-pbr:check` |
| [pBluescript II SK(+)](../../website/en/plasmid-blue.md) | `map-blue` | `map-blue:check` |
| [pET-28a(+)](../../website/en/plasmid-pet.md) | `map-pet` | `map-pet:check` |
| [pETDuet-1](../../website/en/plasmid-duet.md) | `map-duet` | `map-duet:check` |
| [pDONR221](../../website/en/plasmid-donr.md) | `map-donr` | `map-donr:check` |
| [pcDNA3.1(+)](../../website/en/plasmid-pcdna.md) | `map-pcdna` | `map-pcdna:check` |
| [pTRE-Tight-BI](../../website/en/plasmid-tre.md) | `map-tre` | `map-tre:check` |
| [pTRIPZ](../../website/en/plasmid-tripz.md) | `map-tripz` | `map-tripz:check` |
| [pCAMBIA1300](../../website/en/plasmid-cambia.md) | `map-cambia` | `map-cambia:check` |
| [pEarleyGate 201](../../website/en/plasmid-earley.md) | `map-earley` | `map-earley:check` |
| [pSpCas9(BB)-2A-GFP (PX458)](../../website/en/plasmid-cas.md) | `map-cas` | `map-cas:check` |
| [绘制一条比对线段](../../website/en/dotplot.md) | `first-dotplot`、`dotplot-pair` | 单步 |
| [双轴方向与斜率](../../website/en/dotplot-axes.md) | `first-dotplot`、`dotplot-flip-axis` | 单步 |
| [筛选 HSP 并映射颜色与线宽](../../website/en/dotplot-evidence.md) | `dotplot-pair`、`dotplot-length-filter` | 单步 |
| [解读序列比对矩阵](../../website/en/dotplot-matrix.md) | `dotplot-observed-pairs` | 单步 |
| [四序列比对矩阵](../../website/en/case-dotplot.md) | `case-dotplot` | `case-dotplot:pair-count` |
| [组合两张独立图](../../website/en/fusion.md) | `fusion-panels`、`first-fusion` | 单步 |
| [面板排列、标度与图例](../../website/en/fusion-panels-guides.md) | `fusion-scales-and-guides` | `fusion-scales-and-guides:targets` |
| [连接跨面板源区间](../../website/en/fusion-source-links.md) | `first-fusion` | 单步 |
| [自动放大与手工对应](../../website/en/fusion-magnification.md) | `fusion-auto-interval`、`fusion-manual-interval` | `fusion-auto-interval:overview`、`fusion-manual-interval:detail` |
| [放大到真实字符](../../website/en/fusion-characters.md) | `fusion-character-window` | `fusion-character-window:source`、`fusion-character-window:cells`、`fusion-character-window:overview`、`fusion-character-window:window` |
| [六面板比较与序列细节](../../website/en/case-fusion.md) | `case-fusion` | `case-fusion:panel-pairs` |
| [数据与机制](../../website/en/formats.md) | — | 索引或说明 |
| [数据模型与最小表格](../../website/en/data.md) | `prepared-tables` | 单步 |
| [读取序列与注释](../../website/en/import-sequences.md) | `installed-gff`、`gff-to-plot` | 单步 |
| [读取比对与关系](../../website/en/import-relations.md) | `installed-blast`、`reader-reverse-paf`、`installed-members` | 单步 |
| [读取信号与窗口统计](../../website/en/import-signals.md) | `installed-signal`、`coverage-pair`、`coverage-facets`、`window-members` | 单步 |
| [坐标、单位与身份](../../website/en/coordinates-identity.md) | `layout-instances` | `layout-instances:addresses` |
| [验证、筛选与汇总](../../website/en/evidence-operations.md) | `evidence-members` | `evidence-members:observations`、`evidence-members:kept` |
| [定位、切窗与投影](../../website/en/projection.md) | `focus-annotation`、`project-residues` | `focus-annotation:flanks`、`project-residues:protein` |
| [字符比对与位置查询](../../website/en/residue-positions.md) | `alignment-gaps`、`wrapped-position-query` | `wrapped-position-query:wrapped`、`wrapped-position-query:instance` |
| [图形组件的分工](../../website/en/layer-grammar.md) | `fixed-features`、`category-fill` | 单步 |
| [灵活参数与作用范围](../../website/en/parameters.md) | `flex-labels`、`flex-radius`、`flex-radius-order`、`flex-strand`、`flex-radius-error` | `flex-radius-order:order` |
| [按目标尺寸预览和保存](../../website/en/output.md) | `export-size` | 单步 |
| [来源、诊断与性能](../../website/en/diagnostics.md) | `inspect-source`、`measured-stages` | `measured-stages:observed` |
| [API 参考](../../website/en/reference.md) | — | 索引或说明 |
| [项目信息与来源](../../website/en/about.md) | — | 索引或说明 |
| [案例图库](../../website/en/gallery.md) | — | 索引或说明 |
| [版本选择](../../website/en/migration.md) | — | 索引或说明 |
