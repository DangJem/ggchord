# v0.50.0 公开函数的首次运行与默认显示

2026-12-04，以 `c3dbc801` 的包实现及参考页为基线。审计覆盖 58 个函数族的 156 个入口，其中 153 个由包导出，3 个是 ggplot2 原生分面。每个入口对照其形参、参考代码与运行结果。读取器、调色板和查询函数以输出的数据或诊断评价。

## 实际试画

在同一 7 × 5 英寸、120 dpi 画布上，使用 A（100 bp）、B（80 bp）以及 A 20–40 bp 到 B 30–50 bp 的一条连带。对弦图、平行行、辐条、双列分别试画无名称、`geom_seq_label()`、固定负侧 8 mm 三种情况，额外核对视口、单序列圆图、单轨与点图。可直接用下面的最小例重现默认弦图，替换最后一行即可比较布局。

```r
library(ggchord)

refs <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40,
                  saccver = "B", sstart = 30, send = 50)

ggchord(refs) +
  geom_seq() +
  geom_link_ribbon(data = hit) +
  geom_seq_label() +
  coord_chord()
```

| 画布与图层 | 实测 | 建议 |
| --- | --- | --- |
| 弦图、两行共线图加短参考名 | 中点、水平、正侧 3 mm 的默认标签均能显示。弦图上负侧 8 mm 把字移进环内；该设置在平行行上反而触发边界错误。 | 教学起步使用无参调用，或在本节用不到名称时省去该层。指定侧别与毫米值保留给真正讲排版的地方。 |
| 辐条图加同样的默认名称 | 默认几何视口有 1 个名称越界。显式 `coord_radial_synteny(fit = "labels")` 后可放下。 | 首选优化隐式视口对标签的估计，保留明确要求的裁切边界。 |
| 双列图加同样的默认名称 | A/B 各有左右实例。默认报告 2 个边界和 2 个几何障碍；只扩大视口后仍有 4 个几何障碍。 | 优先试验按左右列分别向外放置缺省名称，并在遇到刻度后尝试邻近位置。需要验证反向、换序以及共享参考的多实例，不能只扩大所有图的边距。 |
| 在行首固定序列名 | 基线 API 例显式设置偏移时可运行。保留 `anchor = "start"` 并只撤去精细偏移，2 个名称与已有资源冲突。 | 与双列问题一起评估隐式候选选位。用户明确指定的位置应继续被尊重。 |
| 单轨数值图 | 同样 2、6、4 的信号画在 4 mm 和 15 mm 的轨带上，两者数据相同；4 mm 轨带内的高度差和数值轴明显拥挤。 | 优先评估按单轨/多轨和刻度数给出可读高度。多轨场景需要紧凑排布，避免直接把全局缺省改为 15 mm。 |
| 点图和坐标刻度 | 稀疏点图在缩图中对比度有限；`expand` 的主要区别是边距。完整圆图的首末端点共享接缝，两端位置本身正确。 | 单独评估稀疏点图线条对比度；保留密集图的位置和数据范围。 |

另从 156 个基线参考示例展开各自输入，在独立 R 进程中重新求值。探针只还原被审查函数上显式给出的常见视觉参数，保留数据、测量尺寸、其他图层和声明的统计操作；20 个入口实际移除了这样的参数。154 个完整执行，两例揭示约束：一是上表的行首名称；二是使用 `repeats = "collect"` 的专门示例必须同时指定圈内或圈外布局。普通特征名使用默认绑定可运行。对该轮得到的 104 个非空画面做了静态图像核查。此项评估聚焦典型输入及正常画布，不把示例能运行等同于任意密度都不会冲突。

## 逐函数族结论

每个公开入口在下表出现一次。重点改进项及对应触发数据见上表，其余项保留现行行为或在教程中明确输入条件。

| 函数 | 首次使用时需注意的行为及处理 |
| --- | --- |
| `ggchord()` | 一行名称和长度即可登记参考。骨架通过独立图层添加，空构造器的行为符合 ggplot2 的分层习惯。 |
| `ggchord_data()` | 可选的特征、连接、轨道及字符集合分别为空列表。只登记本课需要的表，不用为空角色准备占位表。 |
| `layer_id()`、`auto_id()`、`auto_anchor()` | 显式标识适合多层引用；自动 ID 在单图内分配，唯一目标可自动锚定。示例只有一层时可省去命名。 |
| `coord_chord()` | 两条参考按全长分配弧长；方向和开口支持从刻度读图。两条短名称沿默认中点可以直接显示。 |
| `coord_circular()` | 一条完整参考能读出圆环和原点。首尾刻度可共享位置，入门页选少量有用刻度；不要改变原点或伪造间距。 |
| `coord_collinear()` | 单行及两条平行行的方向、单位和距离可读。两行加缺省序列名可运行；在行首固定摆放文字需避开端点刻度。 |
| `coord_radial_synteny()` | 两根辐条按均分角度成为相反的直线，只有一条带时可以误以为是共线图。增加第三根辐条比加样式更能解释投影。加入缺省名称时视口需容纳文字。 |
| `coord_sankey()` | 完整参考默认可出现在左右两列。未加名称能画出连带；两份实例的同名文字存在障碍冲突，单纯增大坐标域无法解决。 |
| `coord_dotplot()` | 缺省固定比例和全参考端点对比较有意义。稀疏线段的小图优先评估线条可见度，边缘留白只在端点贴边时有必要。 |
| `facet_null()`、`facet_wrap()`、`facet_grid()` | 三个 ggplot2 原生入口按分面变量决定版面。空分面以及单元格大小取决于面板和数据，无需引入包专用缺省值。 |
| `layout_sequences()`、`suggest_sequence_layout()` | 给定全长即可从默认顺序和方向起步。重复参考或局部窗口才需要实例 ID；排序建议应基于传入的连边。 |
| `layout_dotplot()` | 默认两轴递增。指定查询/目标顺序是为了定义矩阵范围；翻转属于单独的教学步骤。 |
| `geom_seq()`、`geom_seq_arrow()` | 自动骨架按路径选择表现；一条环形参考与多行骨架的轮廓均可辨认。方向箭头作为独立入口有明确用途。 |
| `geom_seq_label()`、`geom_seq_label_center()` | 短名可直接从参考标识取得。默认在路径中点水平放置，正侧 3 mm；居中入口使用零偏移。优先解决发生冲突时的放置候选，保留显式位置。 |
| `geom_seq_break()` | 断口应来自实际分段或用户给出的缺口。不能靠绘图层猜测缺失的区间。 |
| `geom_feature()`、`geom_gene()`、`geom_primer()`、`geom_seq_region()`、`geom_site()`、`geom_restriction_site()`、`shape_feature()` | 基因、引物、点和切口的图形不同。单层能直接读出各自端点；当切口、点和区间叠在同一条骨架上时，适当增大切口是为区分语义。 |
| `geom_feature_label()`、`geom_gene_label()`、`geom_primer_label()`、`geom_site_label()` | 默认绑定唯一对应层。普通基因、引物及位点可直接标记；使用合并重复标签的选项时还需声明合适的圈内或圈外区域。 |
| `geom_link_line()` | 用两端的位置就能画一条连线；默认线条可辨。中点连接只能表示中心位置，不提供同源区间宽度。 |
| `geom_link_ribbon()`、`stat_link_bundle()`、`stat_link_density()` | 只有一对区间即可画带。普通曲线、实心填充和细轮廓能表达两端宽度；汇总图层的颜色和成员数需要按研究问题说明。 |
| `geom_alignment_segment()` | 一条短 HSP 在稀疏点图缩图中偏淡。应区分稀疏图和密集矩阵的可读性，一律加粗会掩盖相邻证据。 |
| `geom_residue()`、`geom_residue_text()`、`geom_residue_tile()` | 字符与瓦片组合适合少量列。默认溢出策略保留色块；讲逐字符时给足物理空间。文本和色块入口能分别突出身份或类别。 |
| `geom_track()`、`geom_track_point()`、`geom_track_line()`、`geom_track_path()`、`geom_track_step()`、`geom_track_col()`、`geom_track_bar()`、`geom_track_area()`、`geom_track_tile()`、`geom_track_interval()` | 点、折线、路径、阶梯、柱形、面积与区间可以共用三行观测。通用轨带默认仅 4 mm，数值起伏及轨道刻度在小图中最难辨认；单轨与多轨应分别试改。 |
| `annotation_seq_scalebar()` | 长度由读者按数据单位给出。短标尺可随骨架解读，默认左下角是适合单面板的起点。 |
| `layout_label_fixed()`、`layout_label_repel()` | 固定与避让的区别在于位置和搜索区域。固定是可复现指令，冲突时应保留明确诊断；自适应只宜用于没有指定位置的标签。 |
| `position_feature_offset()`、`position_feature_avoid_overlap()`、`position_feature_by_category()`、`position_feature_manual_lanes()`、`position_feature_follow()`、`position_feature_by_strand()`、`position_plasmid_inside()`、`position_plasmid_outside()`、`position_transcript_lanes()`、`position_reading_frames()`、`position_site_spread()`、`position_link_endpoints()` | 偏移、分道、类别、逐链、质粒内外、阅读框、位点和连接端点各自改变不同几何量。需要对照时选择真正重叠的数据，保留零偏移及按源行顺序的语义。 |
| `stat_coverage()` | 覆盖率必须有窗口或宽度。显式分母和残窗可手算；缺少单位或参考长度时不能生成看似合理的缺省百分比。 |
| `scale_for()` | 只在多个图层需要独立映射时使用。单一图层优先普通 ggplot2 标度。 |
| `scale_colour_sequence()`、`scale_fill_strand()`、`scale_fill_feature_type()`、`scale_fill_pident()` | 序列、链向、特征类型和一致性各有相应标度。真实映射才需要图例，主体几何的固定样式可以省去标度。 |
| `scale_fill_residue()` | 按字符类别映射颜色后仍能读出字符；缺口和未知类别需要保持可区分。 |
| `guide_seq_axis()`、`guide_track_axis()` | 参考轴自动选角和避让；轨道数值轴允许不同的选择。4 mm 数值轨带中的刻度容易挤在一起，应把候选刻度密度与物理轨宽一并评估。 |
| `theme_ggchord()`、`theme_ggchord_minimal()`、`theme_ggchord_dark()`、`theme_ggchord_publication()`、`theme_ggchord_plasmid()` | 基础、简洁、暗色、白底和质粒五种主题各有不同的外观职责。正文首图使用常规主题足以表达几何，不需先套论文主题。 |
| `as_ggchord_seq()`、`as_ggchord_feature()`、`as_ggchord_link()`、`as_ggchord_alignment()` | 四种转换入口返回参考、特征、连接或字符表。缺省行为影响校验、位置或方向语义，应检查输出字段，不能按外观评定。 |
| `validate_ggchord_data()`、`validate_ggchord_hierarchy()`、`clean_ggchord_data()`、`data_report()` | 验证、关系验证、清理和报告返回问题及证据。保持显式的数据清理和可读诊断，避免为得到一张图自动改写源行。 |
| `filter_ggchord_links()`、`deduplicate_ggchord_links()`、`merge_ggchord_links()`、`bundle_ggchord_links()`、`link_ggchord_clusters()` | 筛选、去重、合并、分箱和聚类决定保留哪些观测。用短表让成员和阈值的影响可核对，输入证据优先。 |
| `find_ggchord_loci()`、`focus_ggchord_data()`、`focus_ggchord_track()`、`segment_ggchord_data()` | 定位、聚焦、轨道聚焦和分段决定窗口、局部坐标与来源身份。默认不能丢掉原始位置或悄悄翻转链向。 |
| `primer_catalog()`、`find_primer_bindings()` | 目录及既有记录查询返回表格，链向与标识属于记录本身；没有单独图形。 |
| `find_restriction_sites()`、`filter_restriction_sites()` | 返回的识别跨度、位置和两条链的边界遵守各自坐标约定；筛选策略由显式规则决定。 |
| `find_common_features()` | 输出已有签名对应的注释，显示外观由消费该表的图层决定。 |
| `build_ggchord_cds()`、`translate_ggchord_cds()` | CDS 的链、分段、相位和遗传密码决定译码。缺少足够证据时应暴露问题。 |
| `project_ggchord_features()`、`project_ggchord_links()` | 区间与连接投影的核心是保留来源、链和有序端点。可手算的小区间能检验结果。 |
| `read_fasta_lengths()`、`read_aligned_fasta()` | 长度和对齐读取的单位、缺口和来源范围会改变解释；只读表时无需绘图主题。 |
| `read_bed()`、`read_bedpe()`、`read_bedgraph()`、`read_bigwig()` | BED、BEDPE、bedGraph 和 bigWig 的区间及信号按文件约定转换。示例给实际字段，保留必要的二进制读取依赖。 |
| `read_blast()`、`read_paf()`、`read_chain()`、`read_delta()`、`read_maf()` | BLAST、PAF、chain、delta 和 MAF 读取器输出原始匹配、方向及来源。delta 的外部解码器是软件依赖，应在该入口说明。 |
| `read_genbank()`、`read_gff3()`、`read_feature_relations()`、`read_signature_matches()` | GenBank、GFF3、关系及签名表各有字段规范。可选软件依赖在相应格式说明；无需读者另找绘图数据。 |
| `read_vcf()` | 变异必须按输入文件的参考与等位信息解释。保持有序源端点及可选读取依赖的可见性。 |
| `ggchord_fusion()` | 具名独立面板即可组合。跨面板数据的连接另由图层表达，不要在首次组合时同时要求指定路由。 |
| `layout_fusion()`、`layout_fusion_grid()` | 显式区域与规则网格分别处理自由布局和整齐排列；自动等宽网格适合两图起步。不同量纲的面板仍需说明。 |
| `register_ggchord_alignment()`、`map_alignment_position()` | 注册与位置查询依据原始字符映射；没有真实字符的数据不能推断逐列碱基。 |
| `view_ggchord()`、`render_policy()` | 固定尺寸预览和渲染策略需要与实际输出画布一致。宽、高、单位在本课属于必要信息。 |
| `export_ggchord_layout()`、`map_ggchord_position()`、`diagnose_ggchord()`、`measure_ggchord_layout()` | 布局导出、位置查询、诊断、设备测量返回不同阶段或条件下的结果；应报告输入与画布，不宜人为补齐原始数据。 |
| `layout_track()`、`add_track()` | 单轨和叠加轨共用轨带布局。多轨紧凑时 4 mm 有用；单轨读高低时 12–16 mm 更清楚。显式厚度与间隔必须优先。 |
| `scale_seq_continuous()` | 本地坐标、自动刻度适合普通参考。读真实局部窗口时需区分显示坐标和来源编号。 |
| `track_limits()` | 按数据或声明域确定信号轴；有明确单位或比较多幅图时应给共同值域。扩大值域会压缩显示差异。 |
| `scales_ggchord()` | 角色推断只应补默认映射，用户标度优先。默认与原生标度的对照可见于同一对序列上。 |
| `pal_ggchord()`、`pal_sequence()`、`pal_strand()`、`pal_feature_type()`、`pal_plasmid()`、`pal_pident()`、`pal_link_pident()`、`pal_signal()`、`pal_residue()` | 九个调色入口返回色值。序列身份、链、残基、连续量含义不同，不能以色数相同作为统一色表的依据。 |
| `scale_colour_ggchord()`、`scale_fill_ggchord()`、`scale_fill_plasmid()`、`scale_colour_link_pident()`、`scale_fill_signal()`、`scale_colour_signal()` | 填充/线色及专用信号、质粒和一致性映射均需匹配数据类型。连续高低和离散身份须保留不同图例。 |
| `fusion_magnify_auto()`、`fusion_magnify_manual()` | 自动与手工详图都需要明确源区间，字符层级还需要真实字符。正确的缩放目的优先于缺省布局的装饰。 |
| `layout_annotations()` | 布局报告越界或障碍冲突时保留诊断。用户明确设置失败处理或区域的语义优先；隐式标签才适合尝试有限的备用位置。 |
