# 位置与注释布局架构审计

2026-12-02，审计对象为 v0.50.0 开发分支的 `496c0875`。结论是保留面向用户的位置、标签、坐标和标度分工。优先拆开执行层的设备测量与标签搜索，并改善边界失败的诊断。现有代码已经用局部重排和快速排除削减了道间试宽的开销。更大的待验证机会在于，密集图为了确定最终物理尺度，多次执行相近的完整构建。

## SnapGene 公开到哪一层

| 问题 | 能从第一方资料确认的事实 | 对比较的影响 |
| --- | --- | --- |
| 哪条特征画在上面 | 坐标重叠时，默认长特征在上、短特征在下，允许用户显式提升某个特征的优先级。 | 这是特征本体的层序规则。由此无法推导文字如何寻位或折线如何绕障。[特征显示优先级](https://support.snapgene.com/hc/en-us/articles/10383910479124-Prioritize-Display-of-Features-in-Map-View) |
| 密集文字如何处理 | 名称拥挤时可以移到圆外。用户可限制大部分特征名只能在圆内；部分名称会随可用空间改变而隐藏，点特征有例外。 | 比较速度和图像时，要同时记录实际显示的名称与来源数。[标签显示设置](https://support.snapgene.com/hc/en-us/articles/10383722725524-Display-Feature-Labels-Below-or-Inside-a-Map) |
| 是否严格按请求的画布导出 | Server 的 PNG 和 SVG 请求均有 `designSize`。文档明确允许调整实际输出尺寸以显示文字，还可分别选择酶、引物、特征等内容。SVG 的 `optimize` 处理冗余属性。 | 应记录实际输出尺寸、显示集、交互重画或首次导出。Server 的说明不能证明桌面程序使用相同求解器。[Server Request API](https://support.snapgene.com/hc/en-us/articles/10387315758100-SnapGene-Server-Request-API) |

查阅了厂商手册、导出 API、版本资料，并以产品名、开发商名和 circular map / label placement / leader / patent 等组合检索源码、论文和技术讨论。本次未找到可核实的 SnapGene 目标函数、候选生成、折线路由、缓存失效或复杂度说明，也没有与本机同条件的 SnapGene 冷导出实测。仅凭界面响应快，无法判定其算法优于 ggchord。

## 同类算法中哪些部分能借鉴

| 工具或研究 | 作者公布的实现或结果 | 在 ggchord 中的适用范围 |
| --- | --- | --- |
| CGView.js 1.6.0 | angled 布局把初始碰撞的相邻圆周标签归组，在组内扇形展开，再处理组间冲突。支持为快速和完整显示分别设置策略。该版本默认只为前 50 个优先标签完整排版，其余在默认位置无冲突时显示。 | 最接近质粒图。ggchord 已按扇区分组并联合选位。可借鉴相邻组的冲突传播，复用前仍须核对跨组文字和引线，不能把少排标签算入等图提速。[作者 API](https://js.cgview.ca/api/Annotation.html) · [固定版本发行源码](https://app.unpkg.com/cgview@1.6.0/files/dist/cgview.js) |
| circlize | `circos.genomicLabels()` 分开建立文字轨和连线轨。`smartAlign()` 顺序扫描标签占用区间，将重叠区间归组，在组中心附近按原顺序铺开并处理边界。 | 可用来比较圈外有序队列的计算量。ggchord 已有有序轴排布；替换候选策略仍须处理引线、曲边和跨图层障碍，也可能改变成图。[作者手册](https://jokergoo.github.io/circlize_book/book/high-level-genomic-functions.html#labels) · [实现](https://raw.githubusercontent.com/jokergoo/circlize/master/R/genomic.R) |
| DNA Features Viewer | 作者论文补充材料 B 对 v2.3 给出伪代码，按区间相交建图，先排本体，再排标签，宽元素优先，选最靠近基线的可用层，处理多行高度。 | 适合简单线性道或区间占位。环形跨零度、旋转字形、一个实体的多个片段和所属道间的净空需要额外几何约束。[作者论文与伪代码，第 11–12 页](https://www.pure.ed.ac.uk/ws/portalfiles/portal/154027581/dna_features_viewer_with_SI.pdf#page=11) |
| MapLibre GL JS | 屏幕空间索引把障碍登记在所有相交网格内。查询局部格子，按 ID 去重。 | 最适合做等图实验。把旋转文字、轨道弧、线段的保守外接框登记到格子，以原顺序对返回项做现有精判。小图保留向量扫描，密集图按实际查询成本选择。[空间索引源码](https://raw.githubusercontent.com/maplibre/maplibre-gl-js/main/src/symbol/grid_index.ts) |
| 边界标注研究 | 已有单侧矩形边界、固定标签槽、滑动端口和正交单折线模型的高效算法。圆形轨道标注中，顺序、端口、候选位置的自由度会改变问题的计算复杂度。 | 可把单侧或单扇区的有序布局当独立子问题来验证。这些论文的最优性或复杂度界限都依赖具体的几何假设。[Benkert 等](https://doi.org/10.7155/jgaa.00189) · [Boundary Labeling in a Circular Orbit](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.GD.2024.22) |

## 公开架构与重构收益

一条注释的典型流程是：用户表和映射确定来源及实体 → 本体 Position 分配道位 → 坐标投影生成锚点和障碍物 → 标签层提出允许的区域、回退和引线要求 → 面板内共同排版 → 按设备实测尺度细化 → 绘制、诊断或导出。多个图层标注同一对象时，`anchor_layer` 明确指向哪个本体；同一来源在分面、Sankey 副本或 Fusion 子图中又有自己的显示实例。[本体计划](../../../R/ggchord-build.R) · [标签请求和选择](../../../R/annotation-candidates.R) · [设备测量](../../../R/render-context.R)

| 职责 | 现状与判断 |
| --- | --- |
| 实体分道 | 12 种领域策略表达避让、手动道、类别、链、阅读框、跟随、位点、连线端点等语义。按实体键对齐比靠行顺序关联可靠。显式 identity 能覆盖场景默认。策略在投影前生效，ggplot2 的位置阶段保留所得坐标；领域策略名有白名单，第三方 Position 没有通用接入协议。[位置策略及输入校验](../../../R/position-feature.R) |
| 场景、标签层、坐标 | `layout_annotations()` 给整个视图提供默认值；标签层控制哪个来源、允许哪些区域及回退；坐标控制显示范围。显式选择可覆盖默认。固定与避让布局的语义分开，多层共同争夺空间时有统一的协调入口。缺点是同一条显式圈外请求能否成立，还取决于相隔甚远的坐标参数，当前报错未能解释这层依赖。[场景策略](../../../R/layout-annotations.R) · [标签层](../../../R/geom-feature-label.R) |
| scale、guide、theme | 序列刻度、标签及所在侧由 scale 和 guide 提供，布局器将固定的轴文字计入障碍。字体和字号改变物理测量；theme 负责外观。将跨层避让放在面板层符合实际依赖。标准 ggplot2 Position 默认处理一层中的各面板，单独一个 Position 无法了解其他层最终的字形和设备边界。[ggchord 标度](../../../R/scales.R) · [ggplot2 Position 扩展接口](https://ggplot2.tidyverse.org/reference/Position.html) |
| 对照 R 生态 | gggenomes 用独立的序列、特征与连接表组织数据和轨道，有利于按领域实体追溯来源。circlize 将环形标签的道与空间显式化，ggrepel 则按真实文字尺寸在设备大小变化时重新排版。ggchord 同时支持数据表、物理车道和跨层协调是合理取舍；公开 API 的复杂度应止于用户需要表达的约束。求解阶段、缓存和空间索引可留在内部。[gggenomes](https://thackl.github.io/gggenomes/reference/gggenomes.html) · [circlize](https://jokergoo.github.io/circlize_book/book/high-level-genomic-functions.html#labels) · [ggrepel](https://ggrepel.slowkow.com/reference/geom_text_repel.html) |

**历史对照分两层。** 最近正式版 v0.29.0 为 `447cba72`。十三图所说的“重构前”是 v0.50.0 开发快照 `6fdb6abc`，当时已有独立标签层和 `anchor_layer`、固定与避让布局、轨道、序列轴及多阶段导出。相对该快照，本轮真正的进步是让本体位置成为可表达和查询的策略，由场景补足未指定值，区分区域、回退和溢出，并导出逐实体、逐注释的 `position` 结果。固定标签默认可有意重叠，自动避让的文字适配也有新的默认语义。这些变化能解决“属于谁、在哪一道、为什么可换区、最后放在哪里”等实际问题。旧快照、机械迁移的同内容配方和含真实切口的新配方分别比较过，不能把所有像素差异归因于 Position。[版本说明](../../../NEWS.md) · [同内容历史对照](../position-plasmids-20261129/report.md)

## 覆盖与实测问题

| 场景 | 证据与判定 |
| --- | --- |
| 单参考圆图、密集分道、群组和引线 | 既有十三张真实质粒样本共 716 条来源、合并后 705 个名称、495 个切口。74 个受相邻道约束的标签及其路线均在所属道间，111 条圈内引线至多一折且先向心，504 条圈外引线均有一个折点。仍有 5 处外侧折点与邻线中段的距离不足一个输出像素。最新一次**性能优化前后**十四张 PNG 相同，这给出了回归基线，不能证明任意输入都能排下。[逐图核对](../plasmid-incremental-20261202/comparison.csv) · [间距与引线审查](../position-plasmids-20261129/label-clearance-20261202.md) |
| 弦图、线性、Sankey、分面 | 本次两条参考各一条基因，短标签相同配方，6 × 4 英寸 PDF。弦图和线性各放置 2/2，Sankey 两侧副本共 4/4，两个单参考圆图分面各 1/1。既有验收另含跨原点、多段实体、手动道、六阅读框、固定轨道和嵌套 Fusion。[既有场景矩阵 A01–A35](../v0.50.0-position.md) |
| 默认坐标范围与失败诊断 | 同样的两条参考换成 `coord_radial_synteny()`，两个单字母均未放置。每条有 90 个坐标有效的候选，公开明细给出 `canvas_boundary`，概要却只报 `search_budget`。单改 `fit = "labels"` 或显式放宽横向辐条的 y 范围，两条都能放置。另一个 5 × 5 英寸圆图只显示一个圈外 ATG，也出现相同的 0/1 → 1/1。默认 `fit = "geometry"` 有意按本体确定范围；当前问题是把这个范围作为硬界之后，失败提示仍引导用户减少标签或增大画布。应保留具体拒因，并按情形提示坐标上的 `fit = "labels"`。[范围生成](../../../R/ggchord-frame.R) · [候选硬界与原因归并](../../../R/annotation-candidates.R) |
| 混合原生 ggplot2 文字 | 圆心领域标签和 `annotate("text", x = 0, y = 0)` 最终同在 (0,0)，诊断零问题。另用普通文字覆盖一个已放置的圈外 ATG，导出的物理文字中心也完全相同。普通层可以绘制，但其字框未登记为领域障碍。应说明诊断的覆盖范围。若确有扩展需求，可让第三方图层显式供给障碍，保留装饰文字有意叠放的能力。[障碍登记](../../../R/annotation-candidates.R) |
| 零行与不适用阶段 | 4 × 4 英寸 PDF 上，有数据的特征层可导出 position。用同表零行子集做特征层，绑定它的空标签层以及没有本体位置记录的骨架，均返回 `unavailable / stage_not_produced`；这些层的 source 和 geometry 可用。下游无法区分“合法保持零行”和“此阶段不适用”。建议按层能力区分有类型的零行结果、`not_applicable` 和真实失败。[阶段捕获与状态判定](../../../R/layout-export.R) |
| 明确的适用范围 | 圆图每个面板只有一个参考；分面支持常规 wrap/grid 与直接分组列；Fusion 的场景策略施加到各个叶视图；Dotplot 走专用对齐线段通路。引擎使用有限候选和有限的联合搜索。搜不到合法放置不构成几何无解的证明。不能从上述场景推断任意投影、扩展图层或任意密度都受支持。[分面](../../../R/facet-layout.R) · [场景作用域](../../../R/layout-annotations.R) · [圈内联合选位](../../../R/annotation-inner-layout.R) |

辐射图和普通文字叠放可以用公开接口复现。

```r
library(ggchord)
library(ggplot2)
s <- data.frame(accver = c("A", "B"), length = c(1000, 1200))
g <- data.frame(accver = s$accver, start = c(120, 300), end = c(200, 400),
  strand = c("+", "-"), label = c("a", "b"), feature_id = c("g1", "g2"))
p <- ggchord(s) + geom_seq() + geom_gene(data = g, id = "body") +
  geom_gene_label(aes(label = label), anchor_layer = "body", id = "lab")
check <- function(plot) diagnose_ggchord(plot, width = 6, height = 4, device = "pdf")
check(p + coord_radial_synteny())$positions
check(p + coord_radial_synteny(fit = "labels"))$positions
q <- ggchord(s[1, ]) + geom_seq() + geom_seq_label_center(aes(label = accver)) +
  annotate("text", x = 0, y = 0, label = "OVERLAY") + coord_circular()
check(q)$issues
lapply(ggplot_build(q)$data[2:3], function(d) d[c("label", "x", "y")])
```

## 性能归因与本次对照实验

| 运行条件 | 实测结果 | 能解释什么 |
| --- | ---: | --- |
| 上轮 README 常规完整 PNG，16.5 × 8 英寸，144 dpi | 105.631 秒 | 84 条位置记录，初排加 6 次实测拟合，7 个尺度内又试了 8 次道宽，共 15 次进入标签求解。求解占 93.142 秒，约 88%。道间试宽 47.193 秒和圈内精排 52.753 秒存在嵌套。 |
| 同轮保留快速排除，单独关闭跨道宽复用 | 107.042 秒 | 与 105.631 秒的差值在单次测量波动内。从上个 144.733 秒基线到 107.042 秒，主要收益在没有跨试宽复用时已经出现。仅扩大缓存覆盖面缺乏充分依据。 |
| 本次直接提供同图、同设备已知的最终尺度，再完整构建并实绘一次 | **30.392 秒** | 重测面板尺度一致，84 条注释、本体位置、各层几何、轴几何和 PNG SHA-256 均相同。仍执行当前尺度所需的道间试宽和标签选择。这个实验事先使用了常规流程的答案。 |
| 上轮 13 张独立质粒图，原画布、110 dpi | 合计 168.191 秒 | 单张 7.389–28.333 秒。只有 pETDuet-1 进入道间试宽，普遍增加复杂缓存可能让其余图付出额外开销。另一轮独立计数中，README 已排版图形表的设备绘制仅 0.073 秒，关闭并写完 PNG 0.047 秒。 |

常规基线与本次实验均预热图形栈，从创建图对象计到关闭 PNG。已知尺度实验在计时前读取基线，用同样的字体、内容和渲染设备，只回放最后一轮的面板保持条件。为排除“只复用旧图”这一解释，它从原始示例重新构建、绘制、测量并核验了各表和文件。常规基线来自上轮，有阶段探针；本次单次回放是条件性实验，耗时差包含多轮构建及其附带的工作，不能据此承诺首次绘图能达到 30 秒。使用既有 [render.R](../plasmid-fit-20261202/render.R) 产生 `readme.rds` 和 `readme.png` 后运行 [replay-scale.R](replay-scale.R)，参数为基线路径前缀和一个新 PNG 路径。[原始计时](../plasmid-incremental-20261202/timings.csv) · [试宽工作量](../plasmid-incremental-20261202/retry-work.csv) · [设备拟合](../plasmid-incremental-20261202/dense-fit.csv)

这里有两层反馈。圈外文字的最终位置影响面板范围，面板范围又改变每毫米对应的图坐标，代码要求相邻两次尺度相差不超过 0.5% 且标签的区域、渲染形式等离散状态稳定。道间试宽发生在各尺度之内，移动内轨既会引入新障碍，也可能释放先前放不下的优先候选。八次试宽沿用 512/672 个初选结果，圈内精排只沿用 3,596/18,457 个已筛选槽位的判定。两层反馈的失效条件不同。若只是原设备原尺寸重复显示同一张已排好的图，现有 `ggplot_gtable(ggplot_build(p))` 可保留图形表供 `grid::grid.draw()` 重画；改字号、尺寸或数据后需要重新排版。[设备循环](../../../R/render-context.R) · [试宽代码](../../../R/position-feature-stack.R) · [已有复用实测](../plasmid-incremental-20261202/report.md)

## 优先级与验收口径

1. **优先改善坐标诊断。** 分别记录搜索是否用尽、候选受限的轴、主要拒因及是否为用户显式限界。上面的 0/2 和 0/1 案例应给出能奏效的提示。明确混合图层的诊断范围；合法零行保持结果类型。这几项直接影响用户判断一张图为何少了标注。
2. **首次成图优先实验更便宜的尺度估计。** 将设备字体测量、内容包络估计与逐候选精排分开；用已确定的本体、中心、轴和外侧队列先估计面板尺度，再做完整求解及实测。布局会随尺度离散跳变，即使两个起点各自收敛，也可能落在不同选解。对于无法证明候选和区域选择等价的情形，保留现有拟合路径。验收同时看完整求解次数、耗时和最终几何。[当前收敛与回退](../../../R/render-context.R)
3. **在单次求解内部实验空间索引。** 先分别计数和计时字形测量、外接框扫描、进入精判的几何对和引线路段重建。优先比较已有的向量粗筛与面板毫米空间的网格粗筛。索引必须覆盖旋转宽字、弧形极值、跨零度、跨格长线和边界接触，去重后按原 ID 顺序精判。稠密或小输入若扫描更快就沿用扫描。引线代码按来源多次汇总全体分段，按所有者维护分段表也是可独立测量的候选。[现有粗筛](../../../R/helpers-label-boxes.R) · [引线路段扫描](../../../R/annotation-leader-barriers.R)
4. **重复查询单独优化。** 同图连续做显示位置查询、带尺寸诊断和导出时，三个入口各自可触发设备构建。只选一层 position 也会构建全图并绘制图形表、采集 guide，再筛选记录。其他图层仍要参与避让；作为内部优化可让这几个消费者共享同一份已测量结果，并延迟与请求无关的绘制资料收集。共享应限定在已解析输入、统计结果、字体设备度量、画布、坐标、图例、面板和图层条件都相同的范围。用户数据函数和外部 Stat 的求值语义也要保持。[位置查询](../../../R/position-query.R) · [诊断](../../../R/diagnostics.R) · [导出](../../../R/layout-export.R)

性能方案均待验证。本轮没有改变包的执行路径。比较时分别报告首次完整导出和同设备重复查询，按相同尺寸、字体、数据、配方和预热串行交替多次测量。等图优化以 README 和十三图逐一对照 PNG、来源、本体、标签、道间净空、折线及轴几何；同时单列不试宽的小图开销。涉及公共构建管线时还要抽查线性、辐射、分面和 Fusion。更改候选策略、放弃部分标签或放大输出画布会改变比较条件，应另行评价。
