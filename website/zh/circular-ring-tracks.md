同心多环质粒演化图最出彩的地方，在于让**每一环只承载真正属于它自己的证据**：一条 `GC%` 曲线安静绕在*最外环*外侧，一条测序深度柱带贴合*内环*，而**中间环**则把功能模块分别贴在面向各自伙伴走廊的内外两侧！组合运用 `layout_track(..., rings = ...)`、`scale_for(..., tracks = ...)` 与 `position_offset_ends()`，就能精准复制旗舰级的层次清晰度。

## 把不同定量轨带定向挂载到指定圆环 {#ring-tracks}

在 `layout_track()` 中传入 **`rings = "Outer"`** 或 **`rings = "Inner"`**，就能把轨带精准钉在单一目标环上，避免无意义的空轴重复出现在每一环。下面 `Outer` 独享蓝灰 **`GC%` 面积轨带**（`baseline = 50`、`position = "identity"`），`Inner` 独享琥珀黄 **`Depth` 柱状轨带**（`0..35`），两者在 12 点钟各拥独立 Y 轴：

{{example:circular-ring-scoped-tracks}}

牢记让这段代码一次跑通的两条关键约束：

1. **务必显式声明 `layout_sequences(order = c("Outer", "Inner"))`：** 否则默认字母序会把 `"Inner"` 误排到最外圈（`r = 1.0`），瞬间触发净距冲突！
2. **在 `geom_track_area()` 上配齐 `baseline = 50` 与 `position = "identity"`：** 非零基线必须搭配 identity 定位，高于 `50%` 才向外长、低于 `50%` 才向内凹。

因为 `sig` 与 `dep` 分属两个独立 `layout_track()` 作用域，即便一条跨 `35–70` 而另一条跨 `0–35`，`scale_for(scale_y_continuous("GC%", limits = c(35, 70)), tracks = "sig")` 与 `scale_for(scale_y_continuous("Depth", limits = c(0, 35)), tracks = "dep")` 也各自独立、毫无干扰！

## 在中间环内外两侧布置功能模块并留出连带呼吸缝 {#two-sided}

在三环序列（`Outer`、`Middle`、`Inner`）中，**中间环**同时连接*内外*两条走廊！如果把 `lacZ`（匹配 `Inner`）和 `f1 ori`（匹配 `Outer`）全都堆在同一侧，画面很快就会拥挤。直接借鉴旗舰案例 `case-circular-rings.R` 的经典手法：**把 `lacZ` 向内推（`position_offset(-1.2)`）面向 `Inner`，把 `f1 ori` 向外推（`position_offset(1.2)`）面向 `Outer`，再用 `position_offset_ends(offset = -1.2, offset2 = -1.2)` 将连带两端略微回缩留白**：

{{example:circular-two-sided-cassettes}}

欣赏这幅三环图如编舞般精密的径向配合：

- **内环走廊（右侧）：** 青绿正向连带从 `Inner` 顺畅连向贴在 `Middle` *内侧面*的青绿 `lacZ` 模块。
- **外环走廊（左侧）：** 扭转的赤陶橙倒位连带从贴在 `Middle` *外侧面*的赤陶橙 `f1 ori` 模块优雅扫向 `Outer`。
- **`Middle` 零碰撞：** 记住 **`position_offset_ends()` 使用有符号物理 `mm`**：**负值**会把连带端面略微向内*回缩*留出干净呼吸缝，正值则向外推送！

## 真实多环发表图的径向物理毫米预算 {#budget}

设计一张带外挂轨带、双面模块与外圈标注的 `10–12 in` 方形多环大图时，建议从外向内预留毫米预算：

| 径向区域 | 常见预算（`mm`） | 设计建议 |
| --- | :---: | --- |
| 外圈文字与折线引线 | `18–26 mm` | 在 `coord_circular()` 中设 `radius = 0.78–0.84` 预留 |
| 外环 GC% 轨带（`rings = "Outer"`） | `7–10 mm`（`thickness = 5–7`、`gap = 2–3`） | 仅放最外环以免挤压内部走廊 |
| 每条环间走廊 | `16–28 mm` | 预留给扭转倒位连带与 `2 mm` 模块色条 |
| 最内环内腔 | 半径 `>= 22 mm` | 保证内模块与可选中心标题疏朗不挤 |

## 定向轨带与连带微缩排查 {#ring-tracks-troubleshoot}

- **轨带意外复制到了每一环上：** 在 `layout_track()` 中显式传入 **`rings = "Outer"`**（精确组名或 `seq_id`）。
- **报错 `Ring 'Inner' (r=1) and 'Outer' (r=1)`：** 补上 `layout_sequences(order = c("Outer", "Inner"))` 确保 `"Outer"` 位于 `"Inner"` 之外。
- **连带端面反而压进了相邻模块色条：** 检查 **`position_offset_ends()`** 正负号——**负值**才是向内回缩留缝，正值会向外推出！
- **同一轨带在不同环上量级差异极大导致小值拉平：** 拆成两个独立 `layout_track()`（如 `circular-ring-scoped-tracks`），或在单轨 `scale_for(..., tracks = "signal", by = "ring")` 中启用 `by = "ring"`。

## 平衡外环轨带对比度与环间走廊透明度 {#multi-ring-ink}

同心多环图同时叠加了最多的视觉平面——外圈定量轨带、闭合双链轨道、双面模块色条、扭转倒位连带以及外翼折线标注。坚持下面三条克制墨迹原则，整图才能始终清透耐看：

1. **环间连带低饱和、无重框（`alpha = 0.42–0.48`）：** 轻柔半透明的色带把匹配模块自然串联，绝不压过深色质粒轨道与基因箭头。
2. **双面模块色条适度饱满（`thickness = 1.8–2.4 mm`）：** 给 `lacZ` 与 `f1 ori` 稍强一点的色彩对比，让读者目光牢牢锁住解释质粒演化历程的功能核心。
3. **外圈 GC% 轨带轻盈柔和（`thickness = 5–7 mm`、`linewidth = 0.5–0.6`）：** 选用沉稳灰蓝（`#4E8BA6`），让组成波动安静充当辅助证据而不喧宾夺主。

## 何时用 `by = "ring"`，何时拆成两条独立 `layout_track()` {#by-ring-tip}

当**每一环测量的都是*同一种*生物学指标**（比如均为测序深度或均为 GC%），仅仅是数值量级悬殊（内环 `10–28` 对外环 `2–7`）时，优先用单轨配 **`scale_for(scale_y_continuous("Signal"), tracks = "signal", by = "ring")`**（如 `circular-multi-ring`）。反之，当内外两环展示**完全不同的数据类型与单位**（如外环 `GC%`、内环 `Depth`）时，请像 `circular-ring-scoped-tracks` 那样拆成两个独立命名轨带（`"Outer"` 上设 `id = "sig"`，`"Inner"` 上设 `id = "dep"`）！

## 彻底记牢 `position_offset_ends()` 的正负号方向 {#offset-ends-sign}

每次用 **`position_offset_ends(offset, offset2)`** 微调径向连带端面与模块色条的距离时，务必确认符号：**负值（如 `-1.2` mm）**会把连带端面*回缩*远离骨架与刻度边缘，留出优雅白边；**正值**则会向外推送并可能盖住相邻模块！在 `200%` 缩放 PDF 预览下扫一眼，就能一眼核验端面留白是否恰到好处。

## 先锁定导出尺寸 `ggsave()`，再精调 `layout_ring()` 半径 {#ring-export-first}

因为 `layout_ring()` 会严格校验**真实物理毫米净距**（`inside + gap + outside`），务必*最先*敲定目标 PDF 物理尺寸（如 `9 × 9`、`10 × 10` 或 `12 × 12 in`）。把一张精调好的 `12 in` 三环旗舰直接硬塞进 `5 in` 小图框时，程序会主动报错并精准指出缺少多少毫米净距，绝不会偷偷把三环压成一团糊面！

## 坚持把外圈折线标注专留给最外环以保护内走廊 {#outer-only-labels}

在三环演化对比（`Outer`、`Middle`、`Inner`）中，如果试图给三环上全部 `40` 个元件都拉出折线引线，两条内走廊很快就会变成纠缠不清的蜘蛛网！直接借鉴旗舰图 **`case-circular-rings.R`** 的克制美学：把**完整的水平折线标注专留给空间充裕的最外环**（如 `pcDNA3.1(+)`）；而中环与内环上的保守模块则通过**统一色彩编码与径向环间流带**自然串联识别，再配以 12 点钟对齐 `angular_gap` 缺口内的简短环名，整张图瞬间通透高级！

## 诚实核验 `geom_track_area()` 与 `geom_track_col()` 的单位与量程 {#ring-scale-honesty}

当用**两条独立 `layout_track()`**（如 `sig` 与 `dep`）在不同环上展示各自定量指标时，务必在 12 点钟每个迷你 Y 轴上清楚标出物理单位（如 `"GC%"`、`"Depth"`、`"CDS cov"`）并锁死整洁 `GC%` 等刻度范围（如 `limits = c(35, 70)` 对 `c(0, 35)`）。绝不让读者靠猜去分辨两环曲线是否共用同一个量纲！

## 为期刊出版导出矢量级锐利的同心多环成图 {#ring-export-vector}

由于同心流带、纤细双面模块箭头和外圈细折线都极度依赖平滑曲线精度，多环终稿请务必首选**矢量 PDF（`device = "pdf"`）或 SVG（`svglite::svglite()`）**（同时另存一份 `300 dpi` PNG 供审稿预览）。别忘了用完全相同的物理英寸尺寸先跑一遍 `measure_ggchord_layout()`，让 `layout_ring()` 在投稿前严格验证好每一条环间走廊的真实毫米净距！

## 添加标签前先核算内环、中环与外环的径向净空 {#ring-track-clearance}

当多环图中有不止一条圆环挂载了定量轨带时，每一环其实都同时占据“骨架本体”（主线与特征）和“外挂光环”（轨带与刻度）。牢记 `layout_ring()` 在最终导出尺寸下执行的精确径向净空公式：相邻两环之间的可用间距，必须同时容纳外环向内延伸的轨带厚度、内环向外延伸的轨带厚度以及指定的毫米 `gap`。在摆放外围引线标签之前先算清这笔简单的算术账，就能彻底避免反复撞车和临时盲调半径的折腾。

## 为什么 `position_offset_ends(offset, offset2)` 用负值把连带拉离骨架 {#offset-ends-detail}

在 `position_offset_ends(offset = 0, offset2 = 0)` 中，正负号决定连带每一端相对于所在圆环锚点沿局部法向如何平移。负值会把端点稍微拉离厚重的特征箭头与骨架主线，留出一圈清爽的呼吸间隙，避免深色 CDS 边框直接扎进彩色同源连带里。实践中建议两端先统一试设 `-1.2` 左右的温和负偏移，顺着弧线检查两端的衔接效果，只有当某一环挂载了比对侧更厚的双侧基因盒时，再做不对称微调。

## 避免多个圆环上的 `geom_track_*()` 图层意外合并图例 {#multi-ring-legends}

当外环展示 `GC%` 而内环展示测序深度时，如果共用同一个默认 `fill` 或 `y` 标度，两种毫不相干的单位就会被硬揉进同一个误导性图例里。正确做法是给每条轨带赋予清晰的唯一 `id`，再通过 `scale_for(..., tracks = "...")` 分别绑定独立标度，并在每个图例标题里写明精确单位（例如区分 `GC%` 与 `Depth (×)`）。反过来，如果两环测量的确实是同一指标且上下限完全一致，就应显式共用同一标度，明确告知读者色阶与高度可以直接横向对比。

## 在期刊栏宽下复核接缝对齐与图例布局 {#seam-legend-width}

挂载轨带的多环图本身偏正方形（`1:1`），如果把图例笨拙地堆在正下方，会纵向压扁圆环绘图区并迫使 `radius` 被动收缩。在宽屏汇报里把紧凑图例移到右侧，或在正方形插图下方只保留至多两排精简横向图例，都能为同心轨带保住可观直径。定稿前用 `device = "pdf"` 或 `svglite::svglite()` 导出一次草稿，并把 `12` 点钟接缝放大到 `200%` 检查矢量描边是否锐利、刻度基线是否齐平、连带两端收口是否干净。
