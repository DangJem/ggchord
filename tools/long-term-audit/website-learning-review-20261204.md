# 从第一次读图到能修改自己的图

2026-12-04。审读对象为 v0.50.0 开发手册。以 `69f35a2b` 的本地双语站为起点，按注册表逐页提取 64 个正式入口的正文、图例、输出和正文链接，并对照英语源、汉语页和展示的 R 脚本。首页、案例索引和 API 入口按能否选对下一页判断。对课程则要求读者能找到输入、预期输出、解释一条记录，并知道换自己的数据时哪些值要一起改。以下是对材料的任务走查，没有招募学习者，也没有用阅读时间推断真实理解程度。[页面注册表](../../website/pages.json) · [此前的逐页题目清单](website-tutorials-20261204.md)

## 可以从手册学到什么

有基本 R 操作经验、刚接触基因组绘图的读者，可以沿一条明确的路线从输入表到单图，比较视图、读取文件，再到分层设色、组合和导出。零生物信息背景的读者可以从第一条匹配起步。从零学习 R 语法、决定采用哪种比对算法、独立判断一个生物学假设是否成立，都还需要其他训练。读懂一条带的端点也不足以证明能独立构造六面板成图。手册应分别提供入门入口、可修改的短例子和供拆读的完整案例。

| 实际走查的任务 | 在原页哪里中断 | 本轮调整和可对照的结果 |
| --- | --- | --- |
| 只读导论，说出这个包为何发展出不同视图 | 开头和入门课重复讲区间，两段历史排在选路之后。读者可以算出 21 bp，却很难说清独立图层或真实窗口的来由。 | 把发展史放到首节，用观测种类、图层独立、多种视图和可追溯的局部四次转变组织。后文说明哪些问题只要端点，哪些还得提供字母。四种视图共用一幅图。[认识 ggchord](../../website/en/meet-ggchord.md) |
| 在新 R 会话出第一张图，改一次数据再保存 | 原文说复制整段，没有讲对象如何形成、为什么有多行加法、PDF 从哪里找。按默认安装依赖的读者稍后还可能遇到 dplyr 未安装。 | 把库、命名、列与加法对到这段实际代码上；将查询终点从 40 改到 50 可以看到 A 覆盖 31 bp 而 B 仍为 21 bp。说明如何找输出目录及何时安装 dplyr。[开始使用](../../website/en/installation.md) |
| 用一个自己的注释文件画出一层基因 | 原页打印一个基因组的 GFF3 记录，下一节又读 pUC19 的 FASTA，两份输入各自正确，却无法组合成同一幅图。 | 新例使用同一份 GFF3 的全长声明和 CDS 行，十行代码读文件并成图。实绘核对八条记录，首段在 13,064–14,554 bp，整条参考长 64,323 bp。读者替换文件时能核对相同的三个量。[从文件到图](../../website/en/import-sequences.md#file-to-plot) |
| 分辨固定色、按类别设色和两个独立图例 | 课程先让新手面对 21 行的双图层双标度例子，之后才讲一种颜色映射。 | 先固定三个区间的填色，再按类别映射，最后回到两条参考，以链向和一致性解释为什么需要两把色尺。三幅图逐步增加读者要做的判断。[多序列配色](../../website/en/styling.md) |
| 从首页直接点一张复杂图，再退回到能看懂的起点 | 七个案例都有分段代码，正文开头原先均没有直接指向其对应基础读图练习的链接。读者从首页进入时，绕过了图库里的入门入口。 | 七页各指出一项最小练习，例如在点图中先读一段线的两个端点，或在 Fusion 中先用一条记录连接两个面板。保留完整案例的拆解顺序和实际图像。[完整案例入口](../../website/en/gallery.md) |

## 各条路径的阅读难点

下表逐项列出进入每页时所需的前置认识，以及可以用来判断读懂与否的具体任务。同组链接表示走查了组内各页。进阶页允许依赖前面的课，判断标准是这个前提是否能被读者找到。

| 入口与多序列页 | 读者可核对的结果及难点 |
| --- | --- |
| [首页](../../website/content-en/home.json)、[认识](../../website/en/meet-ggchord.md)、[开始使用](../../website/en/installation.md) | 首页按外形选题；导论解释为什么同一条观测可以换图；第一课从两张教学表出图。会粘贴 R 代码的读者有入口，搭建整个 R 环境仍是外部前置。 |
| [弦图](../../website/en/chord.md)、[基因](../../website/en/chord-features.md)、[区间与点](../../website/en/multi-sequence-links.md) | 在 A 的尺上指出带的终点 40 与基因起点 60；再比较两层箭头的方向、21 bp 与 6 bp 两条带，最后说出把区间收成中点后丢失的宽度。这三页可以连续作为第一门读图课。 |
| [配色](../../website/en/styling.md)、[布局](../../website/en/multi-sequence-layout.md) | 从一个图例读出类别，再在翻转 B 前后核对端点。重复显示同一个 A 时，还须先理解“参考”和“显示副本”的区别。 |
| [平行行](../../website/en/collinear.md)、[辐条](../../website/en/radial-synteny.md)、[双列](../../website/en/sankey.md)、[四视图](../../website/en/multi-sequence-views.md) | A 20–40 与 B 30–50 构成四页的共同检查点。平行行比较顺序，辐条追踪多目标，双列区分查询与目标。四视图的组合语句可作对照；精读排版需要后面的 Fusion。 |
| 完整案例的[弦图](../../website/en/case-chord.md)、[平行行](../../website/en/case-collinear.md)、[辐条](../../website/en/case-radial.md)、[双列](../../website/en/case-sankey.md) | 原记录、图层片段和完整代码齐备。阅读分别从一条带、跨行、相邻辐条、重复参考副本入手。完整代码分别有 83、76、84、69 行（含空行），只读第一课就逐行敲完的负担很高；七个旗舰页本轮均在开头给出对应的小例。 |

| 圆图与图谱 | 读者可核对的结果及难点 |
| --- | --- |
| [圆图起点](../../website/en/circular.md)、[跨原点区间](../../website/en/circular-intervals.md)、[引物与切口](../../website/en/circular-cuts.md) | 先找到 1 与末位的接缝，再把两段跨缝注释还原为一个特征，最后区分碱基与碱基间的切口。从图谱直接跳入切口课的读者还需补上前两项。 |
| [特征与标签](../../website/en/annotations.md)、[定量轨道](../../website/en/tracks.md)、[拥挤排版](../../website/en/circular-density.md) | 用三个特征、两个名称验证减字仍保留形状；用三个窗口比较位置、宽度和测量值；最后才判断实际画布上的避让。三者解决不同问题，图层变多以后应按观察目标选读。 |
| [目录](../../website/en/plasmid-catalog.md)、[pUC19](../../website/en/case-circular.md)、[pSB1C3](../../website/en/plasmid-psb.md)、[pBR322](../../website/en/plasmid-pbr.md)、[pBluescript](../../website/en/plasmid-blue.md)、[pET-28a](../../website/en/plasmid-pet.md) | 目录能按记录类型择图。pUC19 分开切位数与标注边界数；后四页分别检验独立引物、负/正向箭头的读法、靠近原点和长标签短区间。每页独立运行，理解全部图层仍宜先完成基础圆图。 |
| [pETDuet](../../website/en/plasmid-duet.md)、[pDONR221](../../website/en/plasmid-donr.md)、[pcDNA3.1](../../website/en/plasmid-pcdna.md)、[pTRE](../../website/en/plasmid-tre.md) | 可以观测相邻特征和独立引物、区间和边界、多标签指向的切口、分段特征。pETDuet 和 pTRE 的分段求和涉及 R 列表列，先看被标注对象，再读求和语句。 |
| [pTRIPZ](../../website/en/plasmid-tripz.md)、[pCAMBIA1300](../../website/en/plasmid-cambia.md)、[pEarleyGate](../../website/en/plasmid-earley.md)、[PX458](../../website/en/plasmid-cas.md) | 各自检查一个外侧名称的引线、名中有 primer 的特征来自哪张表、25 bp 短区间的真实宽度和切口数。13 幅图的完整代码为 49 或 59 行，适合按需求查阅。 |

| 点图、组合及其它入口 | 读者可核对的结果及难点 |
| --- | --- |
| [点图](../../website/en/dotplot.md)、[轴向](../../website/en/dotplot-axes.md)、[筛选](../../website/en/dotplot-evidence.md)、[矩阵](../../website/en/dotplot-matrix.md)、[完整点图](../../website/en/case-dotplot.md) | 从四个端点恢复一条线，改变显示轴后读斜率，筛去六列的记录，再辨认空格与有记录的格。能解释一个单元格以后，才宜核对四乘四矩阵里重叠的线。 |
| [Fusion](../../website/en/fusion.md)、[面板与图例](../../website/en/fusion-panels-guides.md)、[跨面板连接](../../website/en/fusion-source-links.md) | 面板摆在一起并不自动建立对应关系，加入一行区间才出现连带。共同训练颜色与收集图例需要分别检查。嵌套路径、重复副本和分面选择都属于进阶定位。 |
| [放大](../../website/en/fusion-magnification.md)、[字符窗](../../website/en/fusion-characters.md)、[六面板案例](../../website/en/case-fusion.md) | 尺度变化可用相同源区间核对；要读出字母还需要字符来源。六面板完整代码含空行达 214 行，适合逐段复核；会运行整段不能代替能解释概览与细节的联系。 |
| [图库](../../website/en/gallery.md)、[项目信息](../../website/en/about.md)、[版本](../../website/en/migration.md)、[API 入口](../../website/en/reference.md) | 图库提供“小例/完整图”两个切入点。来源页适合溯源，版本页帮助选 API，参考页适合已知任务后查函数。逐个 API 的查阅体验属于独立审计。 |

| 数据与机制 | 读者可核对的结果及难点 |
| --- | --- |
| [文件分流](../../website/en/formats.md)、[最小表格](../../website/en/data.md)、[序列与注释](../../website/en/import-sequences.md) | 根据一行记录区分参考、特征、匹配、实测值。本轮补齐一个从真实文件读入到图层的闭环。数据来源缺少全长、单位或身份时，读者仍需回查原始来源。 |
| [比对与成员](../../website/en/import-relations.md)、[信号与统计](../../website/en/import-signals.md) | 可以对照原文查 PAF 半开边界、负链、BLAST 端点，再在短窗口内手算覆盖率。文件解析、覆盖率和比对搜索是不同工作。有些格式依赖额外读取器。 |
| [坐标与身份](../../website/en/coordinates-identity.md)、[证据操作](../../website/en/evidence-operations.md) | 同一参考基因在全长和局部坐标中可逐端点换算。五条记录足以检验筛选、去重、汇总的不同含义。需要先能解释一条未汇总的观测记录。 |
| [CDS 投影](../../website/en/projection.md)、[字符位置](../../website/en/residue-positions.md) | 对一个负链密码子做坐标算术，再对一次 gap 核对列号和真实残基位置。文章给出手算检查；读者仍需理解 DNA、氨基酸、翻译方向，才适合迁移到复杂转录本。 |
| [组件分工](../../website/en/layer-grammar.md)、[灵活参数](../../website/en/parameters.md) | 单一填色与按类别映射是进入标度的短路径。只改变 A 的半径与只改变第二个位置，可辨认命名和顺序。不同函数特有的键和值域仍应查具体参考页。 |
| [导出](../../website/en/output.md)、[诊断](../../website/en/diagnostics.md) | 初学阶段先保存一个具有已知物理尺寸的文件。确有问题再拿同一份测量追踪五个阶段，比较输入、统计和位置。这比要求第一次作图就掌握整套诊断接口更可行。 |

## 史料核对

首次双序列绘图、扩展多序列、分表输入和初次拆层见 [NEWS 早期条目](../../NEWS.md#ggchord-001)。图层独立与 ggplot2 对象按 0.9.0、0.11.0 的实际记录表述；单序列圆图、平行行、定量轨道分别核对 0.13.1、0.14.0、0.15.0。0.27.1 和 0.28 系列按已交付的面板、字符及窗口能力归纳，避免把每个开发快照都写成一次发布。0.29.0 与 0.50.0 的状态分别依据版本记录和当前包版本。[版本记录](../../NEWS.md) · [当前包元数据](../../DESCRIPTION)
