# v0.50.0 网站示例的数据与代码重构建议

2026-12-03。核对基线为 `4cdd1950` 的双语网站和读者可下载的 R 脚本。本方案已获确认。下列原始行数、依赖和准备步骤均以改写前的基线统计。英语与汉语共用相同代码，统计按单语页面或唯一脚本给出。

## 执行后的示例入口

[弦图入门](../../website/en/chord.md)从 A、B 的全长开始，依次加入一条连带和两条不同链向的基因。[定量轨道](../../website/en/tracks.md)用三个给定的信号值作图；[信号输入](../../website/en/import-signals.md)则对照实际 bedGraph 文件及坐标换算。[覆盖率](../../website/examples/window-members.R)保留窗口统计本身，读者可以从三个重叠区间核对结果。

82 个独立手册下载中，63 个教学脚本已改写，其中 6 个仍直接读取本课所讲的文件，19 个完整案例脚本继续精确复现原图。教学下载中加载 dplyr 的数量从 55 降至 15，调用 `filter()` 的从 49 降至 5。API 参考按成员展开所需输入与依赖，两种语言的代码、图和下载共用同一来源。

## 从读者要看懂的第一张图开始

当前弦图例中，读者先要知道三个随包对象的名字，筛出一对登录号，选第一条匹配，再把 `source_strand` 列改名，才能看到连带和基因箭头。这个写法适合回答“怎样用随包噬菌体记录复现这张图”。第一次理解 `geom_link_ribbon()` 时，读者更需要看到：连带的哪一端落在哪条序列、哪段坐标。

建议把多序列入门拆成可单独复制的三个小例，依次画两条骨架、加入一条连带、加入基因。每步在代码块内直接给出该步使用的表。下例示范第三步，A、B 和坐标均为教学构造的数据，单位为 bp。A 的 20–40 bp 与 B 的 30–50 bp 通过一条带相连。另两段箭头分别显示正、负链。脚本已用本地 v0.50.0 绘成静态图。第一次只讲连带时，可以同时省去 `genes` 和 `geom_gene()`。

```r
library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40,
                  saccver = "B", sstart = 30, send = 50)
genes <- data.frame(accver = c("A", "B"), start = c(60, 12),
                    end = c(75, 20), strand = c("+", "-"))

ggchord(reference) +
  geom_seq() +
  geom_link_ribbon(data = hit) +
  geom_gene(data = genes) +
  geom_seq_label(label_layout = layout_label_fixed(side = "negative", offset = 8)) +
  coord_chord()
```

直接列值时，`data.frame()` 适合只有一行的区间。需要按行对照的表也可写成 `tibble::tribble()`。这里的 `geom_seq_label()` 使用 8 mm 偏移，让短标签与弧线、刻度分开。换数据时，读者只需改表中的行和坐标。可复用 A、B 的命名与坐标；每个独立下载的代码块仍应包含本例用到的表。

## 数据来源和例子的职责

| 读者想学什么 | 准备什么 | 页面上保留什么 |
| --- | --- | --- |
| 看见一个图层或参数的效果 | 直接列 1–3 行，字段名就是图层接收的字段 | 图上看得见的差异。画骨架时给名称和长度；加一个基因时再引入起止位点与链。 |
| 比较不同坐标系、方向或布局 | 几页共用同一组可手算的坐标 | 同一段区间在不同布局中的位置。同页的对照组复用底图，单独下载的示例各自完整。 |
| 学习筛选、窗口统计、投影或查询 | 直接列出输入和手算得出的预期结果 | 真正要学的那次操作。例如计算覆盖率时保留重叠、分母和观测成员，让读者能核对。 |
| 理解文件格式、字符证据或生物学注释 | 一小段有出处的记录，或可随包直接读取的最小文件 | 写清来源、单位、切口或缺口的含义。仅有比对端点时，无法从中推断逐列字符。 |
| 复现真实案例 | 实际使用的数据对象、完整脚本和数据选择记录 | 结果图旁提供精确复现入口，同页另链一个独立短例，便于第一次试画。 |

小表使用 A、B 等示意名称。使用真实登录号、基因名和序列时，坐标和字符应可回查。API 参考各例把需要的表放在调用之前，读者从任一函数条目或下载文件进入都能独立运行。直接列值同样适用于按表组织的 tidyverse 代码，数据无需整理的例子只加载真正调用的包。

## 手册与完整案例

当前版本每种语言有 52 个正式手册入口（含首页和 API 索引）。45 页嵌入了 96 处可下载示例，去重后是 82 个 R 脚本。另有四段直接写在页面中的 R 代码，三段用于安装和保存，一段读取 FASTA。七个完整案例各放一个入门预览，图库另有一个显式预览；首页与图库还通过模板分别展示七张入口图。旧地址的跳转页没有独立示例。

**当前负担有多大。** 63 个教学脚本中，53 个只使用随包数据对象，4 个既使用随包对象也读取随包文件，6 个只读取随包文件。55 个加载了 dplyr，49 个调用了 `filter()`，16 个调用了 `slice_head()`。这些是源脚本的实测计数。筛选点图证据正是读者要学的操作；为画第一条连带反复筛两个 accession 和第一行，是可以移掉的准备工作。七个旗舰案例和十三张质粒图共享同一幅 pUC19 图，另计 19 个独立完整脚本。

### 82 个脚本的建议去向

| 建议 | 脚本数 | 如何处理 |
| --- | ---: | --- |
| 直接写好绘图表 | 42 | 在当前代码块声明 1–3 条参考、所需特征或连接。只用到一个类别时无需构造分类列。 |
| 用小输入演示本节操作 | 10 | 先给能心算结果的输入，再保留本节要教的筛选、中点换算、统计、切窗、投影或诊断。 |
| 在原始记录中取一段，直接给出 | 5 | 在代码中直接列出可核对的少数位点、分段或短字符串。图旁给出处、参考方向与坐标。 |
| 保留文件与读取函数 | 6 | 页面列出原文件的一两行，下载文件保留格式、表头、行序与必要元数据。读取格式是这一课的动作。 |
| 保留完整真实案例 | 19 | 复现原图继续使用既有对象、选择规则、图层与画布。旁边的“先试画”改用小输入。 |


### 逐页安排

表中列出当前页面的共享脚本标识。同一标识在数页出现时，只维护一份代码并同步所有引用它的讲解与图注。

| 页面 | 现有可运行示例或预览 | 建议的数据与页内顺序 |
| --- | --- | --- |
| ggchord（`index`） | 首页模板的七张预览 | 保留四组七张真实预览和各自的完整案例入口。首页只介绍能力，不再引入教学对象。 |
| 认识 ggchord（`meet-ggchord`） | 无独立脚本 | 维持概念流程与阅读路径。若正文举例，沿用入门图的 A、B 名称。 |
| 开始使用（`installation`） | `start-comparison`；3 段内联 R | 两条参考 A、B（例如 100、80 bp）加一行连接，直接赋给 comparison。单独保存 PDF；安装区同步调整示例依赖。第一次画图即可对着四个边界找连带。 |
| 从两条序列骨架开始（`chord`） | `first-backbones`、`first-features`、`first-chord` | 首图只有 2 条骨架；第二步加 1 条连带；第三步沿用同样的两条参考与一个连接，再加 2 个基因。同步调换当前的基因与连带两节，让同一张小表每次只引入一个新问题。 |
| 在弦图骨架上标注基因（`chord-features`） | `chord-gene-lanes`、`first-features` | 用 A 上 1 个正链和 1 个负链基因演示分道；保留跨骨架对照时再加 B。比较基因与连带时给 1 条区间连接，把基因放在已知端点之前或内部，读者可心算。 |
| 连接位置与区间（`multi-sequence-links`） | `first-chord`、`paired-ribbons`、`link-midpoints` | 用 2 条区间展示不同带宽。讲位置连接时另给 qpos/spos；讲如何从区间取得中点时才保留计算，一行手算得出整数中点即足够。 |
| 添加标签、颜色与图例（`styling`） | `chord-scoped-colours`、`fixed-features`、`category-fill` | 固定填色与按类型填色复用一张 2–3 行特征表，保持位置不动。分层标度给正负两类基因及两条有不同一致性值的示意连接；绑定标签处保留稳定的实体键。 |
| 调整序列顺序、方向与形状（`multi-sequence-layout`） | `order-orientation`、`layout-equal`、`layout-instances` | 用 A、B、1 条连接对照顺序、反向和等长。显示重复时直接列 top/middle/bottom 三个窗口和两行已指定 qinstance/sinstance 的连接，去掉 join、回填、按真实行序逐个分配实例。 |
| 共线性图（`collinear`） | `views-collinear`、`first-collinear` | 保持与弦图相同的参考表、第一条连接；第二幅直接给宽窄两行。读者可对着同一段坐标比较从弧到行的变化。 |
| 径向共线性图（`radial-synteny`） | `views-radial`、`first-radial` | 先 A→B，再直接给 A→B、A→C 两行，去掉按 subject 分组取首条。参考长度用 100、80、60 等易读整数。 |
| 双列区间关系图（`sankey`） | `views-sankey`、`first-sankey` | 先 1 条 A→B，再加第 2 条不等宽连接。只在讲左右端角色时保留完整列名、左右列以及重复副本。 |
| 比较四种坐标（`multi-sequence-views`） | `guide-four-views`、`views-chord`、`views-collinear`、`views-radial` | 同一条连接、同一对参考，代码先定义一次底图再换四种坐标。单图下载都自带对应小表；四图联排只在本比较页出现。 |
| 四基因组弦图（`case-chord`） | `case-chord`；短图 `first-chord` | 保留真实四基因组完整弦图、数据选取脚本与图例。入门预览仍链接到短例，以“示意数据”区别于真实匹配。 |
| 四基因组共线性图（`case-collinear`） | `case-collinear`；短图 `first-collinear` | 保留实际邻接/跨行记录、基因标签与原始成图尺寸。短例可只展示两行和一条带。 |
| 四基因组径向图（`case-radial`） | `case-radial`；短图 `first-radial` | 保留四条真实辐条、转向与路由。入门预览直接给三条参考和两行连接。 |
| 四基因组双列区间图（`case-sankey`） | `case-sankey`；短图 `first-sankey` | 保留两列对应的真实记录、原图选取与显示顺序。短例继续指向左右端绘法。 |
| 绘制单序列圆图（`circular`） | `puc-backbone`、`first-circular` | 主例用一行圆形参考和 2 条能看出方向的特征；讲整个小环用中性标识 R，原点、首末碱基、区间方向与新表同步。pUC19 全图留在相邻完整案例。 |
| 圆图特征与跨原点区间（`circular-intervals`） | `first-circular`、`circular-split-origin` | 普通区间用 2 条互有重叠的短注释；跨原点例可直接列真实 pETDuet-1 的 5,404–5,420 与 1–2 两段、完整长度 5,420 bp，保留 segments，只画这条注释。 |
| 引物位点与酶切边界（`circular-cuts`） | `circular-primer-sites`、`circular-cut-detail` | 保留 pUC19 的小段实际记录，直接给两条 M13 结合区间和 1 条 EcoRI 切口记录；分别构造两种图层需要的列。用 370–490 bp 概览和 394–403 bp 放大，不从全质粒对象筛位点。 |
| 特征分道与标签绑定（`annotations`） | `first-circular`、`feature-subset-labels` | 一个环、3 条具有 feature_id 的重叠特征、其中两条需要标签。图层 ID、标签的绑定键与排布是本课重点。取消按真实生物分类挑出两条 CDS 的准备。 |
| 在圆图上添加定量轨道（`tracks`） | `gc-bars`、`gc-shared-band`、`circular-gc-overlay` | 以 3 行直接给定的窗口作柱和线，例如给 x 中点、width 和 value，注明三列的单位。若讲区间换算就只在该小节写一次起止→中点/宽。测得 GC 的陈述必须有来源，演示数值则标作示意信号。 |
| 阅读密集质粒图谱（`circular-density`） | `feature-subset-labels` | 用 3–4 条短而相邻的特征、其中 2 个长标签展示拥挤。针对 9 个特征、酶名或真实切口的解说移到 pUC19 完整图，读者可以对照同一问题在密集数据上的表现。 |
| pUC19 完整参考图（`case-circular`） | `case-circular`；短图 `puc-backbone` | 保留 pUC19 的 2,686 bp、原始注释与切割来源；最小骨架预览链接到普通圆图页。 |
| 十三张质粒参考图（`plasmid-catalog`） | `map-psb`、`case-circular`、`map-pbr`、`map-blue`、`map-pet`、`map-duet`、`map-donr`、`map-pcdna`、`map-tre`、`map-tripz`、`map-cambia`、`map-earley`、`map-cas` | 13 张完整图各保留对应质粒记录、脚本、窗口和实际切割次数。目录展示差异及来源，不给 13 份脚本另加简化副本。 |
| 用一条原始 HSP 绘制点图（`dotplot`） | `first-dotplot`、`dotplot-pair` | A/B 两条完整参考，1 行带四端点与 qstrand/sstrand 的示意 HSP，第二图才增至 2–3 行；明确示意记录。若写“实测”，则改为直接列已知方向和端点的真实摘录。 |
| 双轴方向与斜率（`dotplot-axes`） | `first-dotplot`、`dotplot-flip-axis` | 固定同一行 HSP 和两条完整参考，两张图只改 y_orientation。需要展示生物学分链时，再给一个反向记录，并保留其两条链的字段。 |
| 筛选与编码原始 HSP（`dotplot-evidence`） | `dotplot-pair`、`dotplot-length-filter` | 直接给 3 条不同长度的 HSP，再筛到 2 条；保留一次清晰筛选，颜色和线宽各编码哪一列可对表读取。数量、阈值、一致性与比对长度必须随新输入一起更新。 |
| 解读序列比对矩阵（`dotplot-matrix`） | `dotplot-observed-pairs` | 用 A/B 两条参考分别注册在两轴，只供应 A→B 一条 HSP，2×2 的其余三格留空。真实 4×4、32 条 HSP 及 6 种组合的统计放在完整矩阵。 |
| 四序列比对矩阵（`case-dotplot`） | `case-dotplot`；短图 `first-dotplot` | 保留原始 32 条 HSP、各格真实计数和全参考长度。配套短例演示四端点，不能拿聚合矩形代替 HSP。 |
| 组合两张独立图（`fusion`） | `fusion-panels`、`first-fusion` | 一张单参考总览加一张局部或第二参考视图，直接把图命名为 overview/detail。加入跨面板连带的第二例只多 1 行显式带面板路径的连接。 |
| 面板排列、标度与图例（`fusion-panels-guides`） | `fusion-scales-and-guides` | 复用同一两行参考；直接声明两行 panel_path/layer_id 对应表。保留 widths、gap、联合标度和收集图例，正文分别指向可见变化。 |
| 连接跨面板源区间（`fusion-source-links`） | `first-fusion` | 用 overview:A、detail:B 加 1 条跨面板源区间，坐标可对照两幅图中的刻度。介绍点与区间区别时按用途写 qpos/spos 或四边界。 |
| 自动放大与手工对应（`fusion-magnification`） | `fusion-auto-interval`、`fusion-manual-interval` | 总览给 1 条参考、2 条特征和 1 个窗口；自动与手工放大共用同一窗口。手工详图可以只给 1 条已选中的特征。保留窗口身份和命名关系。 |
| 放大到真实字符（`fusion-characters`） | `fusion-character-window` | 直接给 OQ646790.1 的一段真实字符、首个碱基的源坐标及链，交给字符适配器和配准；例如继续使用 11,006–11,029 bp 的 24 个实际字符，并放大 11,014–11,021 bp。无需取完整 Fusion 对象的首 24 行。 |
| 六面板比较与序列细节（`case-fusion`） | `case-fusion`；短图 `fusion-panels` | 保留六面板的真实区间、实际侧翼和独立 CDS 字符来源。无需把短例的示意连带解释为真实案例中的观测。 |
| 数据与机制（`formats`） | 无独立脚本 | 索引专门帮读者选择文件与问题，保留格式、字段和目标页链接。需要看数据格式可直接跳到最短的读文件示例。 |
| 数据模型与最小表格（`data`） | `prepared-tables` | 字段说明的表格与可复制代码共用同一份示意数据。由 2 行参考、2 个特征和 1 条连接开始；点位置、信号和字符只在对应小节给一行。保留构造数据集合的调用。 |
| 读取序列与注释（`import-sequences`） | `installed-gff`；1 段内联 R | 保留 GFF3 读取及内联 FASTA 读取。先展示一条真实 GFF3 注释和简短的 FASTA 格式片段，再给文件路径与读取调用。若继续声称真实 pUC19 长度，实际读取仍须使用完整文件。 |
| 读取比对与关系（`import-relations`） | `installed-blast`、`reader-reverse-paf`、`installed-members` | 保留 BLAST、反链 PAF 与成员关系三个读取器。各给 1–2 行原文件及输出的关键列，定位 PAF 的那一行和负链转换；下载仍保留原文件或清楚注明摘录后的本地行号。 |
| 读取信号与窗口统计（`import-signals`） | `installed-signal`、`coverage-pair`、`coverage-facets`、`window-members` | 读取 bedGraph 的例子保留原始文件；统计例另用 15 bp 参考、3 条闭区间和 10 bp 窗。2–6、5–9 在首窗覆盖 8/10，12–14 在末窗覆盖 3/5。只在分面例增加第二个 subject；导出例保留成员编号。 |
| 坐标、单位与身份（`coordinates-identity`） | `layout-instances` | 复用 top/middle/bottom 三窗口和两条明确指向副本的连接。正文把源坐标、窗口位置、显示实例和归一化面板位置分别对应到这几行。 |
| 验证、筛选与汇总（`evidence-operations`） | `evidence-members` | 采用 3–4 行带标识和长度/一致性的链接，事先安排一组可合并、一条独立。若教学包括去重，必须使其中两行确实重复；保留筛选、汇总和成员追踪的调用。要展示文件与行号时再以最小原文件读取。 |
| 定位、切窗与投影（`projection`） | `focus-annotation`、`project-residues` | 切窗用固定的一个 feature_id、1 条参考和一个加侧翼区间。投影用 1 条边界和 phase 已知的 CDS、1 条 aa 区间，保留从 aa 到 bp 的运算；可用负链整除的示意 CDS 做核验，真实 lacZα 数值仅用于实据案例。 |
| 字符比对与位置查询（`residue-positions`） | `alignment-gaps`、`wrapped-position-query` | Opuntia 例保留 aligned FASTA 读取，尽量就近展示含一个缺口的两行片段。换行查询直接给真实短字符串、起点、链和 line_width；只需跨第二个显示行。给定全序列前不声称得到完整来源序列校验。 |
| 图形组件的分工（`layer-grammar`） | `fixed-features`、`category-fill` | 与颜色指南复用同一 2–3 行具名特征表，固定 fill 与 aes(fill = type) 前后只有映射和相应标度不同；读者可直接核对类别。 |
| 灵活参数与作用范围（`parameters`） | `flex-labels`、`flex-radius`、`flex-radius-order`、`flex-strand`、`flex-radius-error` | 命名标签用 A、B 两行；重排对照用三条可区分不同位置的参考即可。正/负偏移用两条带 strand 的特征；错误例只保留一个不能识别的键。参数表的索引、单位和错误信息一起更新。 |
| 按目标尺寸预览和保存（`output`） | `export-size` | 定义 1–2 个有标签的简单骨架并保存，直接给定宽高单位，保留 ggsave 和测量示范。首图不需要把所有内置参考都画一遍。 |
| 来源、诊断与性能（`diagnostics`） | `inspect-source`、`measured-stages` | 两条骨架、1 条有明确边界的连接、1 个固定 layer_id。数据在进入几何前已完整，教学代码专注 source/mapped/statistic/position/geometry 五个阶段和一次设备测量。 |
| API 参考（`reference`） | 无独立脚本 | 索引继续负责检索与各家族入口；函数家族内各示例另作逐项审查，不在手册脚本数中重复计算。 |
| 项目信息与来源（`about`） | 无独立脚本 | 保留真实案例的数据来源与校验和；补说明普通教学例可使用直接声明的示意表，并列出引用真实小片段的方法。 |
| 案例图库（`gallery`） | 质粒实图预览 `map-duet`；图库模板的七张完整案例预览 | 保留七张完整案例预览及 pETDuet-1 实图。每张图链接到其真实输入、完整脚本和配对短例，避免图库暗示教学示意表能再现整图。 |
| 版本选择（`migration`） | 无独立脚本 | 版本选择与安装导航无需新建绘图数据。 |

### 脚本去重清单

- **直接写好绘图表（42）**　`category-fill`、`chord-gene-lanes`、`chord-scoped-colours`、`circular-gc-overlay`、`dotplot-flip-axis`、`dotplot-observed-pairs`、`dotplot-pair`、`export-size`、`feature-subset-labels`、`first-backbones`、`first-chord`、`first-circular`、`first-collinear`、`first-dotplot`、`first-features`、`first-fusion`、`first-radial`、`first-sankey`、`fixed-features`、`flex-labels`、`flex-radius`、`flex-radius-error`、`flex-radius-order`、`flex-strand`、`fusion-auto-interval`、`fusion-manual-interval`、`fusion-panels`、`fusion-scales-and-guides`、`gc-bars`、`gc-shared-band`、`guide-four-views`、`layout-equal`、`layout-instances`、`order-orientation`、`paired-ribbons`、`prepared-tables`、`puc-backbone`、`start-comparison`、`views-chord`、`views-collinear`、`views-radial`、`views-sankey`。
- **用小输入演示本节操作（10）**　`coverage-facets`、`coverage-pair`、`dotplot-length-filter`、`evidence-members`、`focus-annotation`、`inspect-source`、`link-midpoints`、`measured-stages`、`project-residues`、`window-members`。
- **在原始记录中取一段，直接给出（5）**　`circular-cut-detail`、`circular-primer-sites`、`circular-split-origin`、`fusion-character-window`、`wrapped-position-query`。
- **保留文件与读取函数（6）**　`alignment-gaps`、`installed-blast`、`installed-gff`、`installed-members`、`installed-signal`、`reader-reverse-paf`。
- **保留完整真实案例（19）**　`case-chord`、`case-circular`、`case-collinear`、`case-dotplot`、`case-fusion`、`case-radial`、`case-sankey`、`map-blue`、`map-cambia`、`map-cas`、`map-donr`、`map-duet`、`map-earley`、`map-pbr`、`map-pcdna`、`map-pet`、`map-psb`、`map-tre`、`map-tripz`。

编排时同页并列图可共享页面中已展示的输入。每个独立下载仍应含本例需要的小表，单独复制按钮也应能在新会话执行。数值进入合成数据后，图注统一写“示意”；跨原点、切口、真实字符和完整案例继续提供具体来源。

## API 参考的 58 个函数族和 156 份脚本

参考索引本身提供分类与链接。58 篇函数族文章共覆盖 153 个 ggchord 导出和 3 个 ggplot2 分面入口。逐一核对了 156 份实际供下载的 R 脚本，它们与结构源按准备对象依赖展开的结果完全一致。下表的行数包含加载包和空行，以读者拿到的独立脚本为准。

- 仅 `scales_ggchord()` 与 `fusion_magnify_auto()` 直接引用包数据对象。另有 7 份读取随包文件，其中 6 份是格式读取函数，第 7 份是基于真实序列识别常见特征的 `find_common_features()`。
- 110 份脚本使用共享准备代码，46 份直接写自己的例子。110 份中分别有 17、62、30、1 份展开 1、2、3、4 个准备对象，共 235 次。双参考表 `seqs` 出现 99 次，通用基因表 `genes` 出现 51 次，区间连接表 `links` 出现 21 次。准备块可以在网站源中共用，每个下载只需展开该教学问题真正使用的行和列。
- 三种可优先处理的前置操作是：11 处先建两条参考再选第一行；4 处复制普通连接再改成三条邻近连接；12 处先展开参考和三行通用基因再画基础图，之后才演示主题、组合或输出。单独的 `geom_track_interval()` 甚至先建 7 列基因表，再取其中 4 列作分类区间，最后配置手工颜色。直接写两条带类别的区间就能进入正题。
- 9 个取色函数可继续直接返回颜色。16 个文件读取入口均保留格式解析，其中 10 个目前在脚本中写入短文本，6 个读取随包文件。文本格式适合列出最短合法记录。BigWig 等二进制文件以原格式提供，外部解析器的依赖和实际调用同时保留。字符、转译和投影类示例保留真正使用的字母、缺口、链向或来源映射，教学记录标明为人为构造。

| 函数族及其全部成员 | 当前下载行数 | 建议的示例数据与讲解 |
| --- | ---: | --- |
| `ggchord` | 19 | 只写一条参考的标识、长度，画一条骨架。现有三行基因和第二条参考可移至叠加图层的例子。 |
| `ggchord_data` | 27 | 两条参考、一个特征、一条连接分别直接给表。打印对象的三个具名成员即可读懂容器；需要示范取表作图时单列一步。 |
| `layer_id`、`auto_id`、`auto_anchor` | 9–19 | 显式 ID 只需一个待命名层，自动 ID 用一个骨架。自动绑定用一条带名字的特征和一个标签。普通点示意画布坐标时只留一个点。 |
| `coord_chord` | 27 | A、B 两条长度与一条连带足以展示起始角；删去与坐标变换无关的分类基因和填色。在普通入门页也复用这套坐标。 |
| `coord_circular` | 13 | 直接给一个长度为 100 的圆形参考，即可看出一圈。删去先建两行再切第一行的步骤。 |
| `coord_collinear` | 19 | 沿用 A、B 与一条连接。两个不同全长给出位置和长度参照。 |
| `coord_radial_synteny` | 19 | 沿用同一条连接；若要说明多个方向，请增加 C 与第二条连接。仅在说明旋转时给出起始角。 |
| `coord_sankey` | 19 | 直接写一条 A→B 区间，标清左右角色。只有要比较流向时才加第二条有不同端点的记录。 |
| `coord_dotplot` | 19 | A、B 的完整轴长加上一条两端有方向的模拟 HSP。保留查询和目标轴角色；讲坐标比例时可用一条易读斜线。 |
| `facet_null`、`facet_wrap`、`facet_grid` | 17–19 | 无分面例可用一个骨架；按参考分面用两条参考；按样本分列在两行输入里直接写 sample，不再复制 genes 后加列。 |
| `layout_sequences`、`suggest_sequence_layout` | 17–20 | 顺序、朝向用两条长度不同的参考即可。建议布局的成员保留至少两种候选关系及明确权重，使返回的建议可以解释。 |
| `layout_dotplot` | 19 | 复用点图的模拟 HSP，直接翻转一条轴或指定顺序。轴翻转前后保留同一对端点和链向。 |
| `layout_track`、`add_track` | 15–17 | 同一条参考加三个位置和一个值列；编排一条命名轨道只需一层，讲 add_track 共享轨道才保留两层。 |
| `layout_annotations` | 28 | 一行环形参考加两个有名且相邻的特征，使空间决策能被看见。保持两幅图只有排布选项不同，直接写环形参考及两行输入。 |
| `geom_seq`、`geom_seq_arrow` | 11–12 | 一行参考展示带状骨架，两行不同朝向展示箭头。颜色只在需要识别两条参考时使用。 |
| `geom_seq_label`、`geom_seq_label_center` | 14–15 | 用一个标识可直接作为默认标签的参考演示起点、圆心两种定位。仅保留不遮住骨架或坐标轴所需的偏移。 |
| `geom_seq_break` | 19 | 一条参考，两个不连续的窗口及其显示 ID。保留同一 row_id 和断点符号，删去第二条无关参考。 |
| `geom_feature`、`geom_gene`、`geom_primer`、`geom_seq_region`、`geom_site`、`geom_restriction_site`、`shape_feature` | 16–26 | 普通区间写参考标识与起止；基因和引物补链向；标记写一个位置，切口写上下链边界。形状族的首例只比较两种轮廓，把 11 种轮廓的双坐标系比较作为进阶示范。 |
| `geom_feature_label`、`geom_gene_label`、`geom_primer_label`、`geom_site_label` | 16–31 | 一个已命名的特征图层和两条带 ID、短标签的记录。引物、位点直接写真实语义的表结构；拥挤及重复标签另给同名或相邻记录，保留绑定键。 |
| `geom_link_line` | 14 | 两行参考、一行点对，用 qpos 和 spos。保留现有直接给四列的写法。 |
| `geom_link_ribbon`、`stat_link_bundle`、`stat_link_density` | 19–24 | 普通连带直接给一对区间。两个统计成员直接写三行，两个邻近、一个远离；给成员标识并展示成员数或密度，省掉复制普通 links 再改坐标。 |
| `geom_alignment_segment` | 20 | 一正一反两条模拟 HSP 直观展示斜率；方向标志与两端边界相配。仅在解释颜色时加入一致性字段，保留指定坐标轴所需的设置。 |
| `geom_residue`、`geom_residue_text`、`geom_residue_tile` | 8–9 | 现有两个四列含缺口的字符行即可。文字、色块、两者叠加分别显示；讲换行时沿用同一输入，只设置决定换行的列宽。 |
| `geom_track`、`geom_track_point`、`geom_track_line`、`geom_track_path`、`geom_track_step`、`geom_track_col`、`geom_track_bar`、`geom_track_area`、`geom_track_tile`、`geom_track_interval` | 16–24 | 点、折线、阶梯、柱、面积共享一条参考与三个位置。line/path 直接给乱序三行，bar 用重复位置，col 用已测值，interval 直接写两段状态，删去基因表、选择列和手工调色。 |
| `annotation_seq_scalebar` | 14 | 一条已知长度的参考，加一段可读数的标尺和单位；直接写参考行。 |
| `layout_label_fixed`、`layout_label_repel` | 19–21 | 固定位置只需一个短标签和偏移。避让例保留两三个相近的锚点及足够长的标签，使重叠和排开确实可观察。 |
| `position_feature_offset`、`position_feature_avoid_overlap`、`position_feature_by_category`、`position_feature_manual_lanes`、`position_feature_follow`、`position_feature_by_strand`、`position_plasmid_inside`、`position_plasmid_outside`、`position_transcript_lanes`、`position_reading_frames`、`position_site_spread`、`position_link_endpoints` | 15–24 | 普通偏移写一两个位置；避让、显式道、跟随使用两条直接重叠的区间，分别加 lane 或共有 ID。同链、类别、转录本及阅读框在相应例直接写 strand、类别、组、frame。圆图里外使用一条环形参考；点位扩散直接写邻近两点，端点偏移直接写一对连接。 |
| `stat_coverage` | 21 | 一条 100 bp 参考，两段部分重叠的区间，选择能心算覆盖比例的箱宽，至少留出一个只覆盖部分的箱。直接给 start/end，删去基因表裁列。 |
| `scale_for` | 26 | 保留两个映射 fill 的图层，给其中一个 ID。用两个链向与两种一致性说明独立标度；删去无关的特征类型、标签和连接 ID。 |
| `scale_colour_sequence`、`scale_fill_strand`、`scale_fill_feature_type`、`scale_fill_pident` | 11–18 | 序列颜色用两条参考；链向和类型各用两条有区别的特征；一致性用两条有不同百分比的连接。每例仅列该标度消费的变量和必要坐标。 |
| `scale_fill_residue` | 7 | 保留已有极短带缺口对齐与单个字符的指定颜色。明确字母表；示例可以直接解释一个颜色变化。 |
| `scale_seq_continuous` | 13 | 一条参考足以看到每 200 bp 的刻度与单位。若使用固定断点更易读，就直接写出三个刻度。 |
| `track_limits` | 19 | 给同一参考的两组测值，直接列不同最大值。保留两个图和需共用的数值范围，避免把一套信号先复制再变换。 |
| `scales_ggchord` | 6 | 唯一直接取 seq_data_example 的参考示例。改两行 A/B 参考、一个颜色映射及同一幅图，保留默认与预设的前后对照。 |
| `pal_ggchord`、`pal_sequence`、`pal_strand`、`pal_feature_type`、`pal_plasmid`、`pal_pident`、`pal_link_pident`、`pal_signal`、`pal_residue` | 4 | 九个入口直接取色板即可。给名称、数量或字母表这种实参，保留命名输出。无需参考表、绘图或颜色整理。 |
| `scale_colour_ggchord`、`scale_fill_ggchord`、`scale_fill_plasmid`、`scale_colour_link_pident`、`scale_fill_signal`、`scale_colour_signal` | 11–18 | 离散色用两类别，信号色用三个测值，点连线的一致性色直接写两条不同 pident 的点对；删去先复制 points 再改坐标和一致性的步骤。 |
| `guide_seq_axis`、`guide_track_axis` | 12–15 | 骨架轴用一条或两条参考，选择单一侧面或指定参考；轨道轴用一条参考与三个测值，读者可对照端部刻度。 |
| `theme_ggchord`、`theme_ggchord_minimal`、`theme_ggchord_dark`、`theme_ggchord_publication`、`theme_ggchord_plasmid` | 19–20 | 四种通用主题使用同一幅具备坐标轴和简单几何的最短图，只更换主题。质粒主题直接给一行环形参考及需要的特征，免去抽取和筛选。 |
| `as_ggchord_seq`、`as_ggchord_feature`、`as_ggchord_link`、`as_ggchord_alignment` | 5–12 | 现有外部列名小表是合适的起点。区间连接也直接写所需列。构造对齐时保留等长字符串、明确字母表与缺口，显示一个可辨认的输出变化。 |
| `validate_ggchord_data`、`validate_ggchord_hierarchy`、`clean_ggchord_data`、`data_report` | 12–19 | 直接写一条越界记录，验证报告与裁剪前后都用同一行；层级例在参考表直接给 genome_id，来源报告例保留实际筛选并检查保留的成员。 |
| `filter_ggchord_links`、`deduplicate_ggchord_links`、`merge_ggchord_links`、`bundle_ggchord_links`、`link_ggchord_clusters` | 12–22 | 直接写两高一低、两近一远或一行重复等能触发当前操作的输入。去重、合并、成束以及簇连接各保留一个可核对的结果和原始成员。 |
| `find_ggchord_loci`、`focus_ggchord_data`、`focus_ggchord_track`、`segment_ggchord_data` | 14–27 | 目标特征、带侧翼窗口、两段拆分的坐标都可直接写。局部化一个 feature 的示例可省去从未读取的 links，保留原坐标与局部坐标。 |
| `primer_catalog`、`find_primer_bindings` | 6–9 | 目录调用直接显示一条条目；需要讲别名时另列结果。匹配例保持既有的短字符和显式试验引物，保留能说明跨原点命中的必要条件。 |
| `find_restriction_sites`、`filter_restriction_sites` | 6–7 | 实际的短字符串已经清楚。位点识别保留识别字母与上下切口的输出；筛选示例选含两个可区分结果的输入，筛选前后各报条数。 |
| `find_common_features` | 9 | 识别依赖参考库，保留可追溯、确有命中的小型来源输入。首例首选打印一个匹配的名称和范围，完整 pUC19 环图交给案例；缩短输入需先验证仍能识别该特征。 |
| `build_ggchord_cds`、`translate_ggchord_cds` | 7–8 | 现有九碱基与一条 CDS 就能核对模型及翻译；构建只需编码区表，翻译才提供字母。保留 strand、phase、遗传密码表等与结果有关的信息。 |
| `project_ggchord_features`、`project_ggchord_links` | 8–9 | 沿用小 CDS 模型和一个氨基酸区间；投影连接需要两个父特征，保留两端单位及无缺口假设。显示投影后确切的碱基范围。 |
| `read_fasta_lengths`、`read_aligned_fasta` | 8 | 保留最短 FASTA 或双行带缺口 FASTA。先让读者看见文件的一到两条记录，再看读出的长度或缺口列。 |
| `read_bed`、`read_bedpe`、`read_bedgraph`、`read_bigwig` | 6–8 | BED、BEDPE 和 bedGraph 直接写一到两行格式正确的文本，突出 0 基起点转换。BigWig 保留现有小型二进制文件及选区，并列明可选依赖。 |
| `read_blast`、`read_paf`、`read_chain`、`read_delta`、`read_maf` | 6–8 | BLAST 可用一条合法 outfmt6 文本。PAF 与 Chain 已有极小输入；Chain 仍需 Biopython。Delta 可沿用可运行的示例和 show-coords；MAF 使用现成的小文件或可解析的合法完整块，查看对齐列和缺口。 |
| `read_genbank`、`read_gff3`、`read_feature_relations`、`read_signature_matches` | 6–13 | GenBank 采用可由当前解析器读取的确切记录，说明 Biopython。GFF3 保留一行带头的文本，关系文件用两个可匹配的 feature_id。签名表保留对应格式的合法记录，只输出所讲的三个字段。 |
| `read_vcf` | 12 | 沿用带必要标头、一行含两个 ALT 的 VCF。保留拆出的两个变异及位置，注明 VariantAnnotation 依赖。 |
| `ggchord_fusion` | 20 | 以一条参考生成两个最小具名子图；给两图不同坐标或明确标识，方便观察拼接。组合本身只需图列表，免去无关的三行基因。 |
| `layout_fusion`、`layout_fusion_grid` | 20–22 | 自由布局直接给两个矩形，网格布局直接给两个宽度；共用两个可识别的最小子图，只改布局参数。 |
| `fusion_magnify_auto`、`fusion_magnify_manual` | 15–21 | 区间和窗口直接给值；手动例保留明确指定的 detail 子图。字符级放大可用短的教学用对齐、明确的来源注册和截取范围，替换从 flagship_fusion_example 取前 24 行再索引第 9/16 行。真实全图仍沿用可追溯记录。 |
| `register_ggchord_alignment`、`map_alignment_position` | 7 | 保留已声明字母表的短对齐；注册一个字符图，查询一个实际碱基及一个缺口即可展示源位点存在与不存在的差别。 |
| `view_ggchord`、`render_policy` | 19–21 | 用一张带标签的最小图，保留设备、宽高和单位；自适应策略示例可对照两个目标宽度。背景着色及额外注释无需为预览先行设置。 |
| `export_ggchord_layout`、`map_ggchord_position`、`diagnose_ggchord`、`measure_ggchord_layout` | 14–24 | 查询、测量、诊断和导出共用一张带具名层的简单图及可信设备尺寸；每次查看一个关键结果。查询换行读取一段四字符的实际对齐，保留实例键；讲重用快照时保留一次测量及两次下游查询。 |

## 建议的实施次序与完成条件

1. **先定入门图和跨坐标对照。** 从本文三张小表起步，先改开始使用、弦图、基因和连带，再让共线性、径向和双列布局使用同一组位置。单看表就能指出带的两端，单看图就能辨认两个箭头的链向。用新图重核两语种中所有登录号、坐标、颜色与读数。
2. **再改需要观察差异的机制。** 让覆盖率有重叠且能手算，让颜色有至少两个可分辨的值，让标签示例有真实的空间竞争，让重复参考有一个需要明确选择的实例。点图提供合法的完整轴域、整数端点和方向。字符及切口的解释都能回到输入。
3. **同步修改 API 的公共准备代码和成员例。** 优先处理先建后切、先复制再改字段的准备块。逐函数从网页和下载入口复核实际展开结果。同一族中需要额外数据的成员自己声明，调色板和简单构造器可延用已经简短的调用。
4. **逐个引用入口收尾。** 更换手册脚本后同步英语原文、汉语译文、图注、预览、正文的本地搜索内容以及仍引用旧数值的下载。每个可独立复制的例子从空会话运行，页面代码、下载和新图一致。原有文件格式和完整真实案例保留出处及可重现性。无需为这些教学表增加 R 包依赖或新的随包数据集。

盘点依据为[手册页面名册](../../website/pages.json)、[手册示例清单与输出规格](../../website/handbook-examples.json)、[手册 R 脚本](../../website/examples/)、[API 函数族](../../website/reference-manual/families.json)与[API 示例及公共准备块](../../website/reference-manual/structure.json)。
