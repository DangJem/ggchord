平直的水平标尺让 `coord_collinear()` 成为 ggchord 最擅长表达复杂注释结构的舞台。除了基础的正负链基因分道（`position_lanes_strand()`），线性行尤其擅长呈现**多外显子转录本异构体**、**六阅读框 ORF**、**自动跟随母基因的嵌套蛋白结构域**，以及**背景高亮区、引物与散开点位的协同叠加**。

## 让同一转录本的所有外显子对齐在同一轨道 {#transcripts}

在展示可变剪接或多外显子基因模型时，普通自动打包会把不同异构体的外显子混在同一行。传入 **`position_lanes_transcript(unit = "tx", side = "positive", clearance = 2, lane_gap = 1.8)`** 后，`"tx_1"` 的全部外显子严格锁在第 1 道，`"tx_2"` 的全部外显子严格锁在第 2 道：

{{example:collinear-lane-transcripts}}

正因两条异构体共享正下方的同一套核苷酸刻度，中间外显子的边界偏移（`tx_1` 为 `40–62`，`tx_2` 为 `52–68`）一眼便知。如果某基因拥有五六种剪接异构体，只需把 `clearance` 与 `lane_gap` 略微收紧至 `1.2–1.5 mm` 并在外侧预留足够的 `gap` 高度，整组外显子模型仍能保持整齐清晰的层次。

## 用 `position_lanes_frame()` 清晰排布六阅读框 {#frames}

排查病毒重叠 ORF、移码突变或原核双编码基因时，**`position_lanes_frame(frame = "frame", clearance = 2, lane_gap = 1.2)`** 会将每个阅读框（`1, 2, 3, -1, -2, -3`）分配到各自固定可预期的水平轨道上：

{{example:collinear-lane-frames}}

每个阅读框各自占据独立的物理毫米轨道，读者无需猜测颜色归属，就能同时核查两条链上的全部重叠编码区。在检查长基因组中的假定移码突变时，相邻两条正框或负框轨道上出现一截断裂后立刻衔接的箭头，往往比单纯阅读碱基序列更早暴露测序插入缺失或程序性核糖体移码位点。

## 用 `position_follow()` 让结构域紧跟解算后的母基因 {#follow-domains}

很多注释需要贴附在另一层特征本体之上——例如位于编码箭头内部的 Pfam 结构域、活性位点盒或跨膜区段。如果手工写死 Y 轴偏移，一旦母基因换道就会瞬间错位。

正确做法是给母基因层赋予唯一 **`id = "genes"`** 与 **`feature_id`**，再在子图层 `geom_feature()` 上使用 **`position = position_follow(layer = "genes", by = "feature_id")`**。

{{example:collinear-follow-domains}}

核对图中的三支箭头（`g1`、`g2`、`g3`）：`ATPase` 与 `Catalytic` 稳稳落在骨架上方的正链基因体内，而 `HTH` 自动跟随 `position_lanes_strand()` 将 `g2` 移动到了骨架下方的负链基因体内！

借助这一机制，当你比较不同菌株的同源基因簇并叠加 Domain 注释时，即使某条菌株因额外插入的重叠基因而把某个 CDS 顶到了第 2 道，`position_follow()` 也会自动带着所有内部结构域一起上移，永远严丝合缝嵌在本体箭身内。

## 协同叠加背景高亮区、引物与散开点位 {#primers-sites}

同一张线性面板可以自由叠加多类互不冲突的注释图层，无需合并数据表：

- **`geom_seq_region()`** 在目标扩增子或毒力岛后铺出半透明背景高亮带（`28–88`）。
- **`geom_primer()`** 绘制纤细的正反向寡核苷酸引物箭头，并经 `position_lanes_strand()` 整齐分开。
- **`geom_site()`** 标出单碱基位置（`pos`），再用 **`position_spread(side = "positive", max_displacement = 24, padding = 0.6)`** 将紧邻的三个 SNP（`48, 50, 52`）沿引线扇开，而源坐标丝毫不变：

{{example:collinear-primers-regions-sites}}

这里有一个非常值得注意的视觉层次细节：请始终把 `geom_seq_region()` 写在 `geom_seq_arrow()` **之前**（作为最底层半透明背景洗色），把 `geom_primer()` 与 `geom_site()` 写在骨架箭头**之后**，确保引物尖端与 SNP 菱形锐利醒目、绝不被淡黄色背景带遮暗。

## 理清 `feature_id`、链向规范化与多窗口归属 {#feature-contracts}

将外部 GFF3、GenBank 或结构域预测表导入线性共线性图时，以下三项检查能提前挡掉绝大多数隐性报错：

- **统一链向符号：** 外部表有时使用 `1`/`-1`、`"forward"`/`"reverse"` 或 `NA`。绘前统一整理为规范的 `"+"`、`"-"` 与 `"."`（`read_gff3()` 会自动完成）。对串联重复、调控结合区等无转录方向的特征保留 `"."`，避免箭头误暗示转录极性。
- **保证 `feature_id` 唯一且跨层一致：** 无论使用 `position_follow()` 还是 `geom_gene_label()`，父层与子层都严格通过 `feature_id` 精准配对。建议直接使用 GFF3 `ID` 属性或 `paste(seq_id, start, end, strand, sep = "_")` 构造稳定主键，防止两个同名 `"hypothetical protein"` 发生串位。
- **重复窗口场景同步提供 `instance_id`：** 如果同一条参考在 `windows` 中出现了多份副本，请确保父基因层与跟随子层同时包含 `instance_id`，杜绝歧义绑定报错。

## 共线性分道策略完整速查表 {#feature-reference}

| 位置助手函数 | 关键参数 | 最适用生物学场景 |
| --- | --- | --- |
| `position_lanes_strand()` | `clearance`、`lane_gap` | 将正链（上方）与负链（下方）CDS 清晰分离 |
| `position_lanes()` | `side`、`order`、`priority` | 将同侧重叠区间打包至最少轨道数 |
| `position_lanes_group()` | `by`、`side` | 将功能类别（如 Core 与 Mobile）聚拢成连续色带 |
| `position_lanes_transcript()` | `unit` | 让同一转录本异构体的所有外显子锁在同一水平行 |
| `position_lanes_frame()` | `frame` | 确定性地排布六个阅读框（`+1..+3`、`-1..-3`） |
| `position_lanes_manual()` | `lane` | 严格遵从用户显式指定的整数轨道号 |
| `position_follow()` | `layer`、`by`、`offset` | 让结构域或子标记稳稳贴附于解算后的母特征本体 |
| `position_spread()` | `side`、`max_displacement`、`padding` | 将拥挤的单碱基 `geom_site()` 沿短引线扇开 |

## 物理毫米分道间距的五条实用法则 {#lane-rules}

1. **毫米单位与基因组长度彻底解耦：** 无论标尺全长是 `120 bp` 还是 `120 kb`，`clearance = 2` 与 `lane_gap = 1.5` 都会呈现完全一致的舒展留白。
2. **准确估算总轨高以匹配行间距 `gap`：** 若单侧堆叠了 `k` 条轨道，总占高约为 `clearance + k * thickness + (k - 1) * lane_gap`。在多行共线性图中提前算好这一数值，就能一次性设出舒展的 `layout_sequences(gap = ...)`。
3. **提前为同侧刻度留出高度：** 如果 `guide_seq_axis(side = "positive")` 在骨架上方画了刻度（`~3–4 mm` 高），将上方基因轨设为 `clearance = 4`–`5`，箭头就能干净越过刻度数字而不压字。
4. **不要为了省地方删减重叠注释：** 分道机制忠实保留 100% 的真实特征；若文字显得拥挤，请保留全部箭头、仅在 `geom_gene_label()` 中筛选标签子集（下一节详述）。
5. **用 `position_spread()` 处理密集 SNP 时的冲突提示：** 如果某个狭小热点区簇集了过多单碱基位点、在 `max_displacement` 范围内找不到无重叠摆位，`ggchord` 会明确报错，提醒你增大 `max_displacement`、减小 `padding` 或放大该局部窗口，绝不静默丢弃任何一个突变位点。

## 辨析 `geom_gene()`、`geom_feature()`、`geom_primer()` 与 `geom_seq_region()` 的分工 {#layer-roles}

所有注释几何都共享规范的 `seq_id`、`start` 与 `end`（单点位 `geom_site()` 则使用 `pos`），同时各自携带贴合生物学习惯的默认视觉预设：`geom_gene()` 默认采用齐平方向箭头（`"arrow_flush"`），最契合编码区 CDS 地图；`geom_feature()` 默认采用简洁方框，适合结构域、基因盒与重复元件（也支持 `shape_spec()` 定制分部配色）；`geom_primer()` 绘制纤细的寡核苷酸方向箭头，紧贴碱基网格也不显笨重；`geom_seq_region()` 在操纵子或前噬菌体插入区背后铺开柔和半透明高亮带；而 `geom_site()` 则直接把 `"diamond"`、`"tick"` 或 `"circle"` 锚定到真实单碱基/单残基坐标，绝不人为捏造 `1 bp` 假区间。按真实生物学含义选对图层，既能让脚本一目了然，也能让默认图例符号与读者直觉完全吻合。此外，在多人协作维护同一份注释图谱时，建议为每个功能独立的图层显式命名 `id`（例如区分编码区、结构域与引物）。这样不仅能让后续标签绑定、`position_follow()` 和 `scale_for()` 精准锁定各自目标，还能在增删某一层辅助注释时确保其他层的轨道与配色纹丝不动，真正做到图层独立、互不覆盖。

## 常见分道重叠与手工轨道覆写排查 {#lane-troubleshoot}

- **基因箭头压住了同侧刻度数字：** 当刻度位于同一 `side` 时，将 `position_lanes_strand()` 或 `position_lanes_transcript()` 的 `clearance` 从 `2` 提高到 `4.5 mm`，让第一道箭头干净跨越刻度文字高度。
- **结构域在 `position_follow()` 中跟错了基因：** 检查父 `geom_gene()` 层中的 `feature_id` 是否全表唯一；重复占位名会立刻破坏确定性匹配。
- **版面需要严格指定每条注释所在轨道：** 改用 `position_lanes_manual(lane = "my_lane")` 传入显式整数轨道号（`1, 2, ...`），当视觉对称性比最少轨道数更重要时尤为好用。
- **确保堆叠总高度与相邻行距匹配：** 每次新增第二或第三条注释轨时，顺手复核总堆叠毫米高度与 `layout_sequences(gap = ...)` 的关系，防止最外道箭头擦碰相邻行的连带端缘或刻度数字，保证各层注释在整张图里始终呼吸通透、界限分明。
