经典的 Circos 风格图形之所以信息密度极高又直观易读，关键就在于把定量观测——GC 含量、测序深度、保守性评分或基因覆盖度——直接环绕排布在序列骨架旁。在 `ggchord` 中，定量轨带与坐标系彻底解耦：任何通过 **`layout_track()`** 或 **`add_track()`** 声明的轨带，都能原封不动地贴合在 `coord_chord()` 的圆弧外侧（`side = "positive"`）或内侧（`side = "negative"`）。

最为核心的设计原则是：**物理轨带厚度（`mm`）与数据纵轴范围（Track Y 标度）彻底分离**。两条同样使用 `0..10` 数值标度的轨带始终可以按高度直接比较，即便你为了适应大海报而把 `thickness = 11` 调高也不改变数据比例。

## 在同一外圈轨带中叠加面积与折线 {#area-line}

先用 `layout_track(id, side, thickness, gap, axis_position)` 声明一次轨带，再在所有归属该轨带的 `geom_track_*()` 图层中传入 `track = "signal"`。由于 `geom_track_area()` 与 `geom_track_line()` 都指向 `track = "signal"`，它们会自动共享同一条径向环带与同一根 `0–10` 数值纵轴：

{{example:chord-track-area-line}}

直接对着成图核对两项关键细节：

- **物理留白与数据范围分离：** `thickness = 11` 预留了 `11 mm` 高的环带，并通过 `gap = 3` 距骨架外缘保持 `3 mm` 净距；而 `scale_for(scale_y_continuous("Signal", limits = c(0, 10)), tracks = "signal")` 则负责把数值 `0..10` 映射到这段物理高度上。
- **纵轴挂接位置（`axis_position = "start"`）：** 局部数值纵轴利落附着在序列弧的展示起点处，便于核查峰值高度（A 最高为 `8`，B 最高为 `7`），而不在每段弧上制造多余杂线。
- **避免标签撞上轨带：** 因为信号轨位于 `"positive"`（外侧），将 `geom_seq_label()` 移至 `side = "negative"`（内侧）即可让序列名与定量曲线各自拥有充裕空间。

## 外圈画基线柱形，内圈叠离散热图色带 {#bar-tile}

同一套骨架的两侧可以同时挂载多条相互独立的轨带。下例在外圈 `"gc"` 轨带（`side = "positive"`）用 **`geom_track_bar(stat = "identity", position = "identity", baseline = 50)`** 展示相对 `50%` 基线上下起伏的 GC 含量，同时在内圈 `"class"` 轨带（`side = "negative"`）用 **`geom_track_tile()`** 绘制紧凑的分类热图色带：

{{example:chord-track-bar-tile}}

务必留意本例展示的三条契约规则：

1. **非零基线必须指定 `position = "identity"`：** 只要 `baseline` 不是 `0`（例如 GC% 的 `baseline = 50`），就必须显式传入 `position = "identity"`，并保证该轨带的 Y 轴 `limits`（此处为 `c(35, 70)`）包含基线值 `50`。
2. **分别隔离每条轨带的 Y 轴：** 承载完全不同单位的两条轨带——GC%（`35..70`）与离散色块行（`0..1`）——绝不能共用同一根 Y 轴。在各自的 `scale_for()` 中分别指明 `tracks = "gc"` 和 `tracks = "class"`，即可干净分离两个数值域。
3. **用 `layers = NULL, tracks = "class"` 限定填色图例：** 这会把 `"Class"` 颜色标度严格限制在内圈色块轨带上，不会波及圆内连带或基因层。

`ggchord` 中同样的声明方式适用于全部九种轨带几何：`geom_track_point()`、`geom_track_line()`、`geom_track_path()`、`geom_track_step()`、`geom_track_col()`、`geom_track_bar()`、`geom_track_area()`、`geom_track_tile()` 与 `geom_track_interval()`。

## 用 `stat_coverage()` 从原始区间直接计算分箱覆盖度 {#coverage}

当手头只有原始测序读段、基因注释或重复区间表（`seq_id`、`start`、`end`），还没有预先算好分箱数值时，直接交给 **`stat_coverage()`** 即可在源坐标上精准计算固定窗口内的覆盖比例或平均深度：

{{example:chord-track-coverage}}

映射 `y = after_stat(mean_depth)` 会绘制每个 `20 bp` 窗口内的平均重叠深度（省略 `y` 时默认绘制 `0` 到 `1` 的覆盖比例）。还可通过 `empty_domain = "zero"`（默认真零）、`"na"`（缺测）或 `"drop"` 明确控制零观测参考的展示策略，避免静默混淆“零覆盖”与“缺测”。

## 九种弦图轨带几何速查 {#track-reference}

所有 `geom_track_*()` 图层都接收完全一致的 `track = "<id>"` 目标声明（源自 `layout_track()`），并自动贴合 `coord_chord()` 的圆弧曲率弯曲。按数据的采样结构选用最合适的几何：

| 轨带几何 | 必填位置映射 | 最适用信号类型 |
| --- | --- | --- |
| `geom_track_point()` | `seq_id`、`pos`、`y` | 稀疏数值观测、SNP 评分、基序命中 |
| `geom_track_line()` | `seq_id`、`pos`、`y` | 连续滑窗曲线（GC 含量、保守性） |
| `geom_track_path()` | `seq_id`、`pos`、`y` | 按记录原始顺序连线而不按 `pos` 排序 |
| `geom_track_step()` | `seq_id`、`pos`、`y` | 分段常数区间值与拷贝数分段水平 |
| `geom_track_col()` | `seq_id`、`pos`、`y` | 锚定在零基线上的柱状幅值（`stat = "identity"`） |
| `geom_track_bar()` | `seq_id`、`pos`、`y` | 相对自定义 `baseline` 的双向柱形（需 `position = "identity"`） |
| `geom_track_area()` | `seq_id`、`pos`、`y` | 阴影填充的密度、测序深度或 GC 偏差带 |
| `geom_track_tile()` | `seq_id`、`pos`、`y`（如 `0.5`）、`fill` | 紧凑热图或离散分类状态色环 |
| `geom_track_interval()` | `seq_id`、`start`、`end`、`y`（或 `ymin`/`ymax`） | 不等宽评分区块、CNV 或深度区间 |

## 多轨带径向堆叠与 `scale_for()` 作用域隔离 {#track-stacking}

当你在骨架同一 `side`（`side = "positive"`）声明两条或更多轨带（例如同时放 `"gc"` 与 `"depth"`）时，`ggchord` 会按声明顺序沿径向由内向外逐圈堆叠。每条轨带各自占用独立的物理 **`thickness`**（`mm`）与距上一层或骨架边缘的 **`gap`**（`mm`）。

这种物理独立性意味着每条轨带同样拥有独立的**数值 Y 标度**。请始终把针对某条轨带的 `scale_y_continuous()`（或热图 `scale_fill_*()`）包裹在 **`scale_for(..., tracks = "<id>")`** 中。如果省略 `scale_for()` 而直接添加全局 `scale_y_continuous(limits = c(35, 70))`，它会无差别地作用到图里*所有*轨带上，瞬间压扁 `0..1` 色块轨或裁掉 `0..200` 深度峰。

### 合理选择 `axis_position` 与 `binwidth`

- **`axis_position = "start"`**（默认）在每条弧的展示起点挂接一根简洁的局部纵轴；`"end"` 改挂在末端；`"both"` 同时在两端显示。若想彻底隐藏某条轨带的纵轴（例如离散色块环），请在 `scale_for(scale_y_continuous(..., guide = "none"), tracks = "<id>")` 中传入 `guide = "none"`。
- **`stat_coverage(binwidth = ...)`：** 经验上显式调整 `binwidth`，让每条展示序列大致落入 `15–60` 个分箱最清晰利落。例如在 `50 kb` 噬菌体上，`binwidth = 1000`–`5000` 能清晰勾勒编码密度块，而不会碎成刺眼噪点。
- **`empty_domain` 透明语义：** 对于在原始区间表中**零记录**的已登记序列，`empty_domain = "zero"`（默认）如实画作 `0`，`"na"` 标为缺测，`"drop"` 则跳过不画。如果“没有记录”代表未检测而非实测为零，请务必显式设为 `"na"`。

## 轨带缺测表达、基线选择与径向空间预算 {#track-pitfalls}

在定稿多轨带弦图之前，建议对照以下四项实践核查一遍，能挡掉绝大多数环形定量图的隐性错误：

1. **用 `NA` 如实表达缺测区间，不擅自补零：** 如果测序深度表在未比对上的重复区或组装缺口处缺少数值，除非确认实测覆盖度为 `0`，否则请保留 `NA`。`geom_track_line()` 与 `geom_track_area()` 会在 `NA` 处自然断开，让读者一眼区分“未检测到信号”与“真实为零”。
2. **让 `geom_track_bar()` 的基线具备科学意义：** 测序深度、基因计数等非负数量请直接用 `baseline = 0`（`geom_track_col()`）；只有围绕自然参考中心上下波动的指标——如 `50%` GC 含量、零值 GC 偏斜或对数差异倍数 `0`——才适合用 `geom_track_bar(position = "identity", baseline = ...)`。
3. **避免相邻轨带同时使用高饱和重色：** 将醒目的发散配色留给整张图最核心的那一条定量轨带（如 GC 偏差或状态热图），其余辅助覆盖度或密度轨带改用沉稳的灰蓝、青灰或暖灰，让读者视线自然聚焦在主矛盾上而不丢失定量背景。
4. **先合理分配径向厚度，再考虑缩小字号：** 每新增一条 `layout_track()` 都会按物理毫米占用圆外或圆内的径向预算。在 `160 mm` 画布上同时叠加两条外轨与避让基因标签时，不妨把每条轨带 `thickness` 从 `11 mm` 收至 `6–8 mm`、将 `gap` 收至 `1.5–2 mm`，确保圆心连带仍享有至少一半直径的舒展空间。

### 基因组长度悬殊时的轨带自适应要点

由于各条弧长按序列真实长度成比例分配，而轨带物理高度 `thickness` 固定为毫米，一条 `5 kb` 小质粒和一条 `60 kb` 噬菌体拥有完全相同的纵轴高度，非常适合横向比较峰值大小。但短弧的圆周空间有限，密排的 `geom_track_col()` 或 `geom_track_tile()` 很容易挤成一条细线；遇到长短悬殊的组合图时，优先采用连续平滑的 `geom_track_line()` / `geom_track_area()`，或按比例放宽 `binwidth`，让短伙伴的波形同样舒展易读。

## 综合实战：真实噬菌体同源连带与 CDS 覆盖圈 {#real-multitrack}

最后把同源连带与定量轨带整合到三条真实噬菌体基因组（`MT108731.1`、`MT118296.1`、`OQ646790.1`）上：圆内展示高一致性 BLAST 连带（`identity_pct >= 85`），外圈则叠加按 `5,000 bp` 窗口计算的 **`stat_coverage()`** CDS 覆盖比例环：

{{example:chord-real-multitrack}}

借助 `scale_for()`，圆内连续一致性色标（`layers = "hits"`）与外圈覆盖度 Y 轴（`tracks = "gene_cov"`）互不干扰；将 `geom_seq_label()` 的偏移推至 `offset = 15` 后，所有序列编号平稳落在覆盖圈外围，清爽大气。若后续还想在 CDS 覆盖环外再加一层 GC 含量偏差轨，只需新增一条 `layout_track()` 声明，并把序列标签的 `offset` 顺延增加该轨带的 `thickness + gap`，整圈层次就会依然舒展有序，绝不挤压邻近刻度或标题。
