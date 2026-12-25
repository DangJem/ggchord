流带回答了镜像双列“哪里对齐”，而**注释特征**则回答了对齐区内外“装着哪些基因、基因组岛与变异位点”。所有注释几何——**`geom_gene()`**、**`geom_seq_region()`** 与 **`geom_site()`**——都直接贴合在 `coord_sankey()` 笔直或轻弯的线性 `1..L` 标尺上，所有离轴净距、车道间隔与避让外推均采用**物理毫米（`mm`）**度量，跨任意导出宽度都保持严格一致。

## 用 `position_lanes_strand()` 自动分开正负链 CDS 箭头 {#genes}

若把正链（`+`）与负链（`-`）编码基因直接画在竖直骨架中心线上，重叠箭头立刻会掩盖转录方向。在 `geom_gene()` 中传入 **`position = position_lanes_strand(clearance = 2.0, lane_gap = 1.2)`**，即可自动在**双列两侧**同步把正链基因推向一侧、负链基因推向另一侧，并在骨架线条旁留出利落的物理间隙：

{{example:sankey-gene-lanes}}

从这幅双序列桑基图直接核验三条实用细节：

1. **两项间隙均以物理 `mm` 计：** `clearance = 2.0` 在骨架与首条基因车道之间保留干净的 `2 mm` 通道，防止箭头蹭到刻度；`lane_gap = 1.2` 则确保同链上发生重叠的特征向外错层堆叠时依旧界限分明。
2. **箭头方向严格忠实于链极性：** 红色 `+` 箭头顺 `1 → L` 方向朝下（`start → end`），蓝色 `-` 箭头朝上（`end → start`）。一旦用 `layout_sequences(orientation = c(B = -1))` 翻转 **B**，它的骨架箭头与全部基因箭头也会同步倒转。
3. **借助 `scale_fill_strand()` 全篇统一链配色：** 直接调用 `scale_fill_strand(name = "Strand")`，就能确保桑基图、弦图、共线性图、辐条图与圆环图中的 `+`、`-`、`.` 颜色严格一致。

区分好 **`position_lanes_strand()`** 与 **`position_offset()`** 的分工：面对真实 GFF3 中可能互相重叠的基因，优先使用自动分道堆叠的 `position_lanes_strand()`；仅在无重叠的精选基因集上追求严格对称毫米偏移时，再选用如 `case-sankey.R` 中的显式公式 `position_offset(~ case_when(strand == "+" ~ 2.1, strand == "-" ~ -2.1, TRUE ~ 0))`。

## 无碰撞叠加宽幅基因组岛与拥挤 SNP 位点 {#regions-sites}

比较基因组学配图经常需要用半透明底带突出**致病岛、前噬菌体模块或移动元件**（`geom_seq_region()`），再叠上紧挨在一起的 **SNP 变异或基序位点**（`geom_site()`，如 `pos = 40, 42, 44`）。把 `geom_seq_region(..., thickness = 10, alpha = 0.22)` 铺在骨架后方，并搭配 `geom_site(..., position = position_spread(side = "negative", max_displacement = 22, padding = 0.6))`，即可让每一枚位点都独立可数：

{{example:sankey-regions-sites}}

沿着双列上的 **A** 与 **B** 核查四层细节：

- **图层先后让底带温柔退到刻度背后：** 把 `geom_seq_region()` 放在 `geom_seq_arrow()` *之前*，暖黄色的 `Island` 色带（`25..65`）便会柔和衬在骨架与刻度后面而不会将其冲淡。
- **物理带厚与序列长度无关：** `thickness = 10`（`mm`）无论套在 `100 bp` 还是 `100,000 bp` 的骨架上，始终向两侧各延伸对称的 `5 mm`。
- **引线底端锚定真实坐标，绝不丢点：** 在 **A** 的 `pos = 40, 42, 44` 处，`position_spread()` 让三根引线稳稳扎在标尺真实位点上，同时沿 `"negative"` 侧以 `padding = 0.6 mm` 的间距把三枚菱形整齐扇形散开，绝不静默丢弃或合并任何变异记录。
- **孤立位点原地安放：** **B** 上位于 `pos = 50` 的单个 `Motif` 菱形毫无拥挤，因此它稳稳停留在骨架中心线上。

## 合理规划镜像走廊中的注释侧向 {#sides}

在竖排 `coord_sankey()` 中，**左列**的开阔外翼位于 **`"negative"`**（朝向画布左缘），而**右列**的开阔外翼位于 **`"positive"`**（朝向画布右缘）。据此安排各层位置能省去大量后期挪标签的麻烦：

| 视觉元素 | 竖排 `axis = "y"` 推荐侧向 | 关键参数 |
| --- | --- | --- |
| 主同源流带 | 中央走廊 | `geom_link_ribbon(avoid = "smooth")` |
| 基因组岛底带 | 居中衬于骨架背后 | 最先添加 `geom_seq_region(thickness = 10, alpha = 0.22)` |
| 重叠 CDS 注释 | 双侧对称自动分道 | `position_lanes_strand(clearance = 2.0, lane_gap = 1.2)` |
| 查询端拥挤 SNP | 左列外翼 | `position_spread(side = "negative")` + `instance_id = "left:..."` |
| 定量轨带（`GC%`、覆盖度） | 远离刻度的外翼 | `layout_track(side = "negative")` + `layout_sequences(gap = 18)` |

## 加标签前先备齐稳定键 `id` 与 `feature_id` {#keys}

只要后续打算添加 `geom_gene_label()`（详见 `3.5.9`）或通过 `scale_for()` 隔离调色板，最好一开始就在 `geom_gene()` 上写清 **`id = "genes"`**，并在 `aes()` 里映射唯一 **`feature_id`**。这两把钥匙能让标签绑定与填充标度彻底免疫后续的排序、过滤或新增额外注释层（如 `id = "trnas"`）。

## 真实病毒与细菌 GFF3 导入时的透明过滤原则 {#filtering}

当真实噬菌体或细菌基因组带着 `50–200` 条 CDS 时，把每个仅 `120 bp` 的微小假想 ORF 全部画出来只会在双列两侧堆出难以辨认的碎点。建议像 `sankey-intermediate` 那样在 `dplyr` 中做透明的展示级筛选（如 `genes |> filter((end - start + 1) >= 1200)`），在图注中清楚注明长度阈值，同时把**未经筛选的完整 `genes` 表**单独保留，专供基因总数统计与 `stat = "coverage"` 覆盖度轨带使用！

## 基因车道、区段底带与拥挤位点排查 {#features-troubleshoot}

- **相邻 CDS 箭头仍略微蹭边：** 把 `lane_gap` 从 `1.2` 增至 `2.0`（`mm`），或略微收窄 `geom_gene()` 的箭头厚度 `thickness`。
- **半透明底带遮暗骨架箭头：** 将 `geom_seq_region()` 移至 `+` 链中 `geom_seq_arrow()` 的*上方*，确保底带衬在标尺后方。
- **加了 `position_spread()` 后 SNP 菱形依然堆叠：** 检查 `padding` 是否为正值（`0.6–1.0 mm`），并确保 `max_displacement`（`mm`）留够展开整簇的余量（拥挤簇常取 `12–22 mm`）。
- **链方向配色与流带一致性配色冲突：** 为两层分别赋予显式 `id`（`"hits"`、`"genes"`），并用 `scale_for(..., layers = ...)` 各自隔离。

## 严格区分 `geom_gene()` 极性箭头与 `geom_seq_region()` 背景区段 {#gene-vs-region-sankey}

虽然 `geom_gene()` 与 `geom_seq_region()` 都接收一基闭区间升序坐标（`seq_id`、`start`、`end`），但两者表达的生物学层级截然不同。请把 **`geom_gene()`** 专留给具明确链极性的编码基因、tRNA 与调控盒，用箭尖诚实传达转录方向；把 **`geom_seq_region()`** 留给无向的复合跨度区间——如致病岛、前噬菌体区段、重复阵列或低 GC 凹槽——让柔和半透明色带静静衬在骨架和单个基因箭头背后，绝不与方向箭头争抢注意力。

## 用 `position_spread()` 精细驯服高密 SNP 变异簇 {#spread-tuning}

当十几处点突变扎堆在短短 `50 bp` 的热点区段内时，协同调整 `position_spread()` 的两个物理参数：**`padding`**（相邻菱形边缘间的物理留白，常取 `0.5–1.0 mm`）与 **`max_displacement`**（拥挤标记允许外推的最大包络距离，`mm`，单位 `mm`）。在左侧查询列选用 `side = "negative"`，能让散开的引线优雅朝左页空白展开，绝不刺进中央流带走廊。出图后记得检查确认每根引线底端依然稳稳扎在真实碱基刻度上——`ggchord` 绝不会悄悄删掉或合并重叠 SNP！

## 翻转 `orientation = -1` 后注释如何保持绝对同步 {#flipped-annotations}

由于 `geom_gene()`、`geom_seq_region()` 与 `geom_site()` 全部共享 `layout_sequences()` 的底层投影变换，一旦将序列 **B** 翻设为 `orientation = c(B = -1)`，它在**镜像双列两侧**的全部 CDS 箭头、基因组岛区间和 SNP 位点位置都会自动严丝合缝地同步反转！你绝不需要手工换算 `L - start + 1` 或篡改原始 `strand` 列——源数据表保持绝对纯净，画面则始终准确传达真实转录极性。

## 叠加多种注释时的三层克制墨迹法则 {#annotation-ink}

当同一张桑基图同时包含基因组岛、CDS 箭头与 SNP 位点时，按三层视觉权重安排轻重：最底层半透明 `geom_seq_region()` 底带保持 `alpha = 0.18–0.22`；中间层沉稳骨架（`linewidth = 1.0–1.2`、`"grey30"`）搭配精致 CDS 箭头（`thickness = 2.0–2.4 mm`、细描边 `0.15 mm`）；把最鲜亮的高饱和强调色仅留给你希望读者第一眼锁定的关键变异位点或核心操纵子，画面自然耐看高级。

## 在真实噬菌体尺度下协调 `thickness` 与 `clearance` {#viral-gene-sizing}

从 `100 bp` 教学小表迁移到 `30–70 kb` 噬菌体基因组时，记住**物理毫米尺寸不会随基因组长度缩放**！在常规 `8 × 6 in` 至 `12 × 16 in` 画布上，搭配 `linewidth = 1.1` 骨架时，默认基因厚度（`thickness = 2.0–2.4 mm`）、离轴净距 `clearance = 2.0 mm` 与车道间距 `lane_gap = 1.2 mm` 最为均衡耐看。切勿把 `thickness` 缩到 `1.4 mm` 以下——过于纤细的箭头在期刊缩略图里会丢失尖头轮廓，`+` 与 `-` 链极性也会难以一眼辨认（单位 `mm`）！

## 让 `geom_site()` 的形状与图例兼顾黑白印刷可读性 {#site-shapes}

当同一条序列上需要区分两类点状注释（例如 **SNP 变异** 与 **保守催化基序**）时，建议尽可能同时使用**颜色与形状双重编码**（如 `shape = "diamond"` 对比 `"circle"` 或 `"triangle"`）；点 `size` ，确保图面转成黑白印刷依然清晰可辨。点尺寸保持在克制的 `2.4–3.2 mm` 区间，既能让 `position_spread()` 紧凑扇形展开，又不会喧宾夺主压过核心同源流带。

凡在同一张图里混搭 `geom_seq_region()`、`geom_gene()` 与 `geom_site()`，定稿前请务必按真实导出尺寸（`ggsave(..., width = ..., height = ...)`）预览复核一次，确保细引线、箭头尖端与菱形边框在最终印刷比例下依然锐利分明。
