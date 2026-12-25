连带告诉你两段基因组“哪里同源”，而**注释特征**则告诉你同源区内外“装了什么基因和位点”。在 `coord_spokes()` 星图中，每一条编码序列（`geom_gene()`）、宽幅基因组岛（`geom_seq_region()`）以及单碱基位点（`geom_site()`）都直接共享辐条的线性 `1..L` 标尺——这意味着箭头绝不会被拉成扭曲的月牙弧，而且所有以**毫米（`mm`）**度量的间隙在任何序列长度和倾角下都保持严格一致。

## 用 `position_lanes_strand()` 自动分开正负链 CDS 箭头 {#genes}

当正链（`+`）与负链（`-`）编码基因同时落在同一根辐条轴线上时，重叠的箭头很快会掩盖基因顺序与转录极性。在 `geom_gene()` 中传入 **`position = position_lanes_strand(clearance = 2.0, lane_gap = 1.2)`**，就能自动把正链基因推向辐条一侧、负链基因推向另一侧，并在骨架线条与首条注释车道之间留出清晰的物理安全距离：

{{example:spokes-gene-lanes}}

直接从这张极简星图里核验三条实用的几何性质：

1. **离轴间隙与车道间距均采用物理 `mm`：** `clearance = 2.0` 在每条骨架两侧留出干净的 `2 mm` 缓冲走廊，防止基因箭头粘住刻度或骨干线；`lane_gap = 1.2` 则确保当同链上两个重叠基因向外错层堆叠时，相邻 CDS 实体之间始终保持利落的白色间隔。
2. **箭头方向诚实编码生物学链极性：** 顺着每条辐条从 `pos = 1` 到 `pos = L` 的方向观察。红色 `+` 箭头指向坐标递增方向（`start → end`），蓝色 `-` 箭头则指向相反方向（`end → start`）。日后即使通过 `layout_sequences(orientation = c(B = -1))` 翻转 **B** 辐条，**B** 的骨架箭头和其上的全部基因箭头也会同步倒转，保证转录极性在科学上始终自洽。
3. **配合 `scale_fill_strand()` 统一链配色：** 无需每张图手写十六进制色值，`scale_fill_strand(name = "Strand")` 直接提供经过发表验证的 `+`、`-` 与无链（`.`）标准配色——与 `ggchord` 弦图、共线性图以及质粒图谱全站视觉语言完全一致。

同时请区分 **`position_lanes_strand()`**（自动按链分道）与 **`position_offset()`** 的适用场景；日常用 `position_lanes_strand()`，精密对称用 `position_offset()`：前者会自动按链分组并对同链重叠特征逐道外推，最适合真实高密注释；后者则接受显式有符号 `mm` 表达式（例如四基因组旗舰案例中的 `~ case_when(strand == "+" ~ -2.25, strand == "-" ~ 2.25, TRUE ~ 0)`），适合在无重叠的精选基因集上追求毫米级绝对对称的排布效果。

## 叠加宽幅区段与密集单碱基位点且零碰撞 {#regions-sites}

真实科研配图很少只画 CDS 箭头。你常常需要先用半透明底带标出**致病岛、前噬菌体模块或耐药基因簇**（`geom_seq_region()`），再叠加在 `100 bp` 标尺上可能彼此仅隔 `2 bp` 的 **SNP 变异、催化残基或基序位点**（`geom_site()`，如 `pos = 40, 42, 44`）。如果不做避让，三枚挨得极近的菱形就会叠成一团难以计数的色块。将 `geom_seq_region(..., thickness = 10, alpha = 0.22)` 与 `geom_site(..., position = position_spread(side = "positive", max_displacement = 22, padding = 0.6))` 组合起来，即可一次优雅解决两类标注：

{{example:spokes-regions-sites}}

仔细检查辐条 **A** 与 **B** 上的四层工艺细节：

- **图层顺序让底带温柔退到骨架后方：** 把 `geom_seq_region()` 写在 `geom_seq_arrow()` *之前*，米黄色 `Island` 区段（`25..65`）便会柔和地环绕 **A** 辐条，而不会冲淡深色主骨架和穿越其中的刻度线。
- **物理宽度相对骨架两侧严格对称：** 由于 `thickness = 10` 以 `mm` 计，无论最终导出画布尺寸如何缩放，这段基因组岛始终在骨干两侧各伸展 `5 mm`。
- **拥挤 SNP 通过引线精准散开且不丢点：** 在 **A** 的 `pos = 40, 42, 44` 处，`position_spread()` 把每根引线底端牢牢锚定在标尺的**真实原始坐标**上，同时沿 `"positive"` 侧将三枚菱形以 `padding = 0.6 mm` 的间距整齐扇形散开，让你一眼数清 3 个独立 SNP——绝不会静默丢弃或合并任何记录。
- **孤立位点原地贴合骨架：** 辐条 **B** 在 `pos = 50` 处的单个 `Motif` 菱形周围毫无拥挤，因此 `position_spread()` 把它稳稳留在坐标线上，不做任何多余位移。

请注意 **`max_displacement = 22`** 限制了拥挤菱形向外推离骨架的最大物理距离（`mm`）。如果相邻两条辐条之间的扇区偏窄，可将 `max_displacement` 上限调低至 `10–14 mm`，防止外推的 SNP 引线扇面靠近邻居辐条的注释车道。

## 统筹分配辐条两侧与外挂轨带、主连带的关系 {#sides}

在任何辐条图里，每根辐条只有两个侧面（`"positive"` 与 `"negative"`），却常常需要容纳**主坐标刻度**、**CDS 基因箭头**以及**定量轨带（`layout_track()`）**三类元素。动手写标签前先规划好“谁站哪一侧”，就能从源头避开绝大多数遮挡冲突：

| 辐条两侧布局方案 | 最适用的场景 | 推荐搭配参数 |
| --- | --- | --- |
| 连带走开阔扇区，正负基因对称分居两侧 | `2–3` 条噬菌体轻度比较（每条 `<= 15` 个 CDS） | `position_lanes_strand(clearance = 2.0)` + `geom_link_ribbon(avoid = "smooth")` |
| 基因排在 `"positive"` 侧，刻度放在 `"negative"` 侧 | 注释较密集的单链或病毒核心区段 | `position_lanes_strand(side = "positive")` + `guide_seq_axis(side = "negative")` |
| 定量轨带挂 `"positive"`，岛底带铺后台，SNP 放 `"negative"` | 耐药岛配 GC% 或覆盖度分析 | `layout_track(side = "positive")` + `position_spread(side = "negative")` |
| 固定对称偏移包裹细骨架 | 精细排版并配手工微调标签的旗舰图 | `geom_gene(position = position_offset(~ case_when(...)))` + `geom_gene_label()` |

## 用 `feature_id` 与 `id` 保持注释实体可追踪 {#keys}

只要后续打算添加基因标签（见 `3.4.8` 的 `geom_gene_label()`）、隔离独立的链色标度（`scale_for(..., layers = "genes")`）或进行程序化几何诊断（见 `3.4.11` 的 `diagnose_ggchord()`），建议一开始就为 `geom_gene()` 配齐两个稳定标识：

1. **图层身份（`id = "genes"`）：** 给下游 `scale_for()` 与 `geom_gene_label(layer = "genes")` 提供唯一无歧义的引用句柄，今后即使再叠加第二个注释层（例如 `id = "trnas"` 或 `id = "repeats"`）也绝不会相互覆盖。
2. **实体稳定键（`feature_id = ...`）：** 在 `aes()` 中映射唯一行键（例如 `paste(seq_id, start, end, strand, sep = "/")` 或官方基因位点编号）。这样标签图层只针对精选子集精确绑定到目标基因箭头，即便日后排序或筛选数据框也不会错位。

## 基因车道、区段底带与拥挤位点排查 {#features-troubleshoot}

- **使用 `position_lanes_strand()` 后相邻 CDS 箭头仍略微擦碰：** 把 `lane_gap` 从 `1.2` 增大至 `2.0`（`mm`），或略微收窄基因 `thickness`，让堆叠车道之间恢复清爽留白。
- **区段底带遮暗了刻度或骨架箭头：** 把 `geom_seq_region()` 移到 `+` 链中 `geom_seq_arrow()` 的*上方*，确保半透明色带画在深色标尺和箭头背后。
- **加了 `position_spread()` 后密集 SNP 仍然挤在一起：** 检查 `padding`（`mm`）是否为正值（如 `0.6–1.0`），以及 `max_displacement`（`mm`）是否足以容纳整簇位点的总展开宽度——一簇 `3` 枚 `2.8 mm` 的菱形至少需要 `10–14 mm` 的可用位移预算。
- **某条辐条的正链箭头居然指向了中心轮毂：** 排查该辐条是否设置了 `layout_sequences(orientation = -1)`。翻转展示方向会合法地使 `pos = 1 → L`（连同 `+` 链箭头）朝内指向圆心，而真实源坐标读数丝毫不变。
- **链方向图例意外与连带一致性图例合并冲突：** 分别为 `geom_gene()` 与 `geom_link_ribbon()` 赋予 `id = "genes"` 和 `id = "hits"`，再把两条标度各自包进 `scale_for(..., layers = ...)` 彻底隔离。

## 绘图前透明筛选密集特征而不扭曲统计口径 {#feature-filtering}

在注释紧凑的噬菌体或细菌组装序列（单条 `60 kb` 辐条上往往密布 `50–200` 个 CDS）上，把每个仅 `120 bp` 的假想 ORF 全都画出来，只会把骨架两侧填满难以辨认的碎点，却无助于看清保守功能模块。更专业的做法是在 `dplyr` 中做透明的展示级筛选——例如 `spokes-intermediate` 中的 `genes |> filter((end - start + 1) >= 1200)`——并在图注里白纸黑字注明该长度阈值。同时务必把**未筛选的完整 `genes` 表**单独保留下来，凡涉及总编码基因数、基因密度或覆盖度轨带（`stat = "coverage"`）计算时，一律引用完整源表，绝不让绘图过滤影响科学统计结论。

## 明确区分 `geom_gene()` 箭头与 `geom_seq_region()` 底带 {#gene-vs-region}

虽然 `geom_gene()` 与 `geom_seq_region()` 都接收一基闭区间升序坐标（`seq_id`、`start`、`end`），但它们传达的生物学语义截然不同。凡是**链极性（`+`/`-`）具有明确意义**的单体元件——如开放阅读框、tRNA、转座酶或操纵子成员——应选用 **`geom_gene()`**，让尖头方向诚实表达转录走向；而对于**无向或复合跨度区域**——如致病岛、低 GC 凹槽、前噬菌体区间、重复序列区或扩增子覆盖范围——则应选用 **`geom_seq_region()`**，让平直柔和的半透明底带安静铺垫在骨架与 CDS 箭头*背后*，绝不与方向箭头争抢视觉焦点。

## 旋转或翻转辐条时留意 `position_lanes_strand()` 的双侧对称 {#lane-symmetry}

记住 `"positive"` 与 `"negative"` 严格跟随每根辐条的局部坐标系旋转。在竖直朝上的 `0°` 辐条上，`+` 链基因位于左侧，`-` 链基因位于右侧；一旦某根辐条转到水平方向（`90°`）或被翻设为 `orientation = -1`，左右两道车道的屏幕位置也会随之旋转，但相对于该辐条 `1 → L` 轴的生物学极性始终完全正确。每次修改 `start_angle` 或 `orientation` 后务必重新预览整图，确认更厚的那一侧堆叠车道没有蹭到末端序列名或外挂坐标刻度！
