定量信号曲线——GC 含量、测序深度、保守度评分或离散基因组状态——能把一张静态质粒示意图升级为信息丰满的环形基因组浏览器。`ggchord` 在 `coord_circular()` 上提供**两套互补的轨带语法**：轻便快捷的 **`add_track()`**（适合单环快速叠加），以及显式声明的 **`layout_track()`**（适合内外双侧多轨带、独立 `scale_for()` 作用域与同心多环）。

## 用 `add_track()` 快速叠加单环定量轨带 {#add-track}

对于单一轨带环（例如在柱状分箱上同时叠加折线趋势），**`add_track()`** 可将多个 `geom_track_*()` 图层直接打包并共享同一物理厚度 `thickness`（`12 mm`）：

{{example:circular-gc-overlay}}

`geom_track_col()` 与 `geom_track_line()` 在 `add_track()` 内优雅共享同一份 `windows` 表，且因为全环只有一条轨带，直接用全局 `scale_y_continuous(name = "Signal (a.u.)", limits = c(0, 8))` 即可干净掌控 Y 轴范围。

## 用 `layout_track()` 在圆环内外并排挂轨 {#dual-tracks}

当同一质粒需要同时展现**两条语义完全不同的轨带**——例如在 `side = "outside"` 挂围绕 `baseline = 50` 波动的 **`GC%` 偏差柱状轨带**，同时在 `side = "inside"` 铺设 **`Core`、`Island`、`Mobile` 分类色块带**——应切换为显式 `layout_track()` 搭配 `scale_for()`：

{{example:circular-track-inside-outside}}

逐一确认四条直接核对自 `R/` 源码的硬约束：

1. **非零 `baseline` 必须配 `position = "identity"`：** 只要 `baseline != 0`，`geom_track_bar()` 与 `geom_track_area()` 都会严格校验；加上 `position = "identity"` 后高于 `> 50%` 的柱条向外长、低于 `< 50%` 的柱条向内缩！
2. **`axis_position` 仅接受 `"start"`、`"end"` 或 `"both"`：** 隐藏离散色块带（`cls`）刻度请用 `scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "cls")`，切勿写 `axis_position = "none"`。
3. **用 `bounds = "clip"` 让边界色块对齐接缝：** 靠近 `pos = 1` 与 `pos = L` 的色块在 12 点钟处齐头贴合而不外溢。
4. **用 `layers = NULL, tracks = "cls"` 彻底隔离轨带 `fill` 配色：** 确保红蓝 `GC > 50%` 柱条与 `Core`/`Island`/`Mobile` 三色瓦片各自拥有独立图例！

## 在真实 `pUC19.fna` 上绘制滑动窗口 GC% 曲线 {#real-gc}

接下来直接读取随包自带的 **`pUC19.fna`** DNA 序列，计算真实的 **200 bp 滑动窗口 GC%**，围绕 `baseline = 50` 绘入双链质粒轨道内侧：

{{example:circular-real-gc-coverage}}

观察 `geom_track_area(..., position = "identity", baseline = 50)` 如何紧贴 `pUC19.dna`（`2,686 bp`）内环优雅展开，直观凸现 `1,000–2,000 bp` 间的 GC 波动，同时把中心空间完整让给 `geom_seq_label_circle_center()`！记得用 `scale_for(scale_y_continuous("GC%", limits = c(30, 75), breaks = c(40, 50, 65)), tracks = "gc")` 让 12 点钟处的小轴清晰易读。

## 环形轨带几何选型速查表 {#track-table}

| 轨带几何 | 最佳适用信号 | 关键参数 |
| --- | --- | --- |
| `geom_track_area()` | 平滑 `GC%`、覆盖度（`stat = "coverage"`） | `position = "identity"`、`baseline`、`binwidth` |
| `geom_track_bar()` | 正负偏差（`GC - 50%`） | `position = "identity"`、`baseline`、双色 `fill` |
| `geom_track_col()` | 测序深度、计数、直方图分箱 | `width = span`、`fill` |
| `geom_track_line()` | 叠于柱条之上的趋势折线 | 可直接组合进 `add_track()` |
| `geom_track_tile()` | 离散基因组状态色带 | `bounds = "clip"`、`guide = "none"` |

## 环形轨带常见报错排查 {#tracks-troubleshoot}

- **报错 `a nonzero baseline requires position='identity'`：** 请在 `geom_track_bar()` 或 `geom_track_area()` 中显式加上 **`position = "identity"`**。
- **色块带在 12 点钟 `1 / L` 接缝处溢出：** 给 `geom_track_tile()` 加上 `bounds = "clip"`。
- **外圈 `GC%` 轨带贴顶被截断：** 把 `coord_circular(radius = ...)` 回调至 `0.72–0.80` 并加上 `fit = "labels", clip = "off"`。
- **两条含 `fill` 映射的轨带抢夺图例：** 用 `scale_for(..., layers = NULL, tracks = "<id>")` 隔离第二条轨带。
- **内环轨带蹭到中心标题 `geom_seq_label_circle_center()`：** 适度收窄轨带 `thickness`（`6–10 mm`）或保持 `radius >= 0.80`，留出宽阔内腔。

## 为真实环状 GC% 轨带选择合适的滑窗大小与步长 {#window-size}

在 `pUC19.fna`（`2,686 bp`）上，**`200 bp` 滑窗、每 `100 bp` 步进**恰好生成 `25` 个平滑采样点——既能敏锐勾勒富 GC 的 `ori` 复制起点与较低 GC 侧翼的差异，又不会沦为锯齿毛刺。不同量级的环状分子按下面比例缩放最为稳妥：

| 环状分子类型 | 推荐滑窗宽度 | 步长 | 推荐轨带 `thickness`（`mm`） |
| --- | :---: | :---: | :---: |
| `2–10 kb` 质粒 | `150–300 bp` | `50–100 bp` | `8–12 mm` |
| `30–100 kb` 噬菌体 / BAC | `1–2 kb` | `500 bp` | `7–10 mm` |
| `1–6 Mb` 细菌染色体 | `20–50 kb` | `10 kb` | `6–9 mm` |

另外请务必牢记：**未测序的 `N` 缺口分箱应诚实保留为 `NA`**，切忌盲目填成 `0% GC`——否则填 `0` 会陡然扎出一根毫无生物学依据的虚假尖峰！

## 清晰区分快捷 `add_track()` 与显式 `layout_track()` {#add-vs-layout}

**`add_track()`** 仅推荐用于**只挂唯一一条定量轨带的轻量单环快图**（例如 `circular-gc-overlay`），把 `geom_track_col()` 与 `geom_track_line()` 打包写在一处最省代码。一旦需要**两条及以上轨带**、**多环定向挂轨（`rings = "Outer"`）**、**独立 `scale_for()` Y 轴**或**独立的离散 `fill` 图例**，请立刻改用显式 **`layout_track()`** 声明，给每条轨带赋予唯一 `id` 与精确的 `side`/`gap`/`thickness`。

## 化解 12 点钟 `GC%` 小轴与 `1 / L` 接缝刻度的碰擦 {#gc-axis-clearance}

在默认顺时针圆环（`start_angle = 0`）上，**`1 / L` 闭合接缝刻度**与 **`layout_track(axis_position = "start")` 迷你 Y 轴**正好都汇聚在 12 点钟方向！参考 `circular-real-gc-coverage` 的干净做法：在内环轨带留出 `gap = 3 mm` 并将 `"GC%"` 设为简短刻度 `breaks = c(40, 50, 65)`，使 `40`、`50` 与 `65` 整齐停靠在 `1 / 2686` 接缝正下方。若 12 点钟位置还叠加了启动子箭头，只需将主刻度改到 `guide_seq_axis(side = "positive")`（顺时针环的外侧），即可让内轨带与外刻度彻底分家！

## 直接用 `stat = "coverage"` 基于 GFF3 区间计算环形覆盖度轨带 {#circular-coverage}

在细菌染色体环上绘制基因密度时完全不必手写滑窗循环：直接把原始 CDS 区间表（`seq_id`、`start`、`end`）传入 **`geom_track_area(..., stat = "coverage", binwidth = 25000)`** 并搭配 `scale_for(scale_y_continuous("CDS cov", limits = c(0, 1)), tracks = "cov")`。`ggchord` 会在各分箱内自动算出精确的编码碱基占比，让脚本既精简又高度可复现！

## 在细菌染色体闭环上绘制 GC skew `(G - C) / (G + C)` {#gc-skew}

在细菌染色体与大型环状噬菌体中，**GC skew** 的符号翻转能精准揭示**复制起点（`oriC`）与终点（`ter`）**！只需在 R 滑窗循环里计算 `(G - C) / (G + C)`（遇 `G + C == 0` 诚实记为 `NA`），将它画在 `side = "inside"` 的 **`geom_track_area(..., position = "identity", baseline = 0)`** 中，再在 `side = "outside"` 配一条围绕 `baseline = 50` 波动的双色 `GC%` 偏差柱状轨带（`geom_track_bar()`）。双链骨架内外兼备两条组成学曲线，让 `coord_circular()` 瞬间变成教科书级微生物基因组图谱！

## 为 12 点钟外圈轨带小轴留足 `ggsave()` 导出边距 {#track-margin-export}

留意 `circular-track-inside-outside` 顶部 12 点钟处向上舒展的 **`GC%`** 刻度（`40`、`60`）。在导出 PDF 时，务必在 `r = 1.0` 外圈上方预留 `8–12 mm` 安全余量——既可通过 `coord_circular(radius = 0.78–0.82, fit = "labels", clip = "off")` 自动留白，也可顺手在 `theme()` 里补上一句 `plot.margin = margin(12, 12, 12, 12)`，确保 `"GC%"` 小轴标题绝不会贴上主标题或 PDF 裁切边。

## 核验三层 `fill` 并存时的 `scale_for()` 精准隔离语法 {#dual-track-scales}

一旦同一个圆环同时存在**三套映射了填充色的图层**——例如基因层 `geom_feature(id = "genes", aes(fill = type))`、柱状轨带 `geom_track_bar(track = "gc", aes(fill = gc > 50))` 与色块条带 `geom_track_tile(track = "cls", aes(fill = state))`——请牢记 `scale_for()` 的精确隔离写法：**`layers = "genes"`** 锁定特征层，**`layers = NULL, tracks = "gc"`** 锁定柱状轨带，**`layers = NULL, tracks = "cls"`** 锁定色块条带！显式写出 `layers = NULL` 能彻底防止轨带配色意外串染到注释箭头或内部弧带上。

## 为定量轨带选用色盲友好且耐黑白打印的克制配色 {#track-palettes}

请避免在 `GC%` 偏差或表达量变化轨带上使用刺眼的纯红纯绿配色。推荐使用灰蓝（`#4E8BA6`）搭配沉稳赤陶橙（`#B54F39`）围绕 `baseline = 50` 展开，`state` 离散色块则保持克制的 `Core` 青绿、`Island` 琥珀黄与 `Mobile` 灰紫组合——转成黑白灰度预览时依然层次分明、一眼可读。

## 在环形轨带中正确应对 `bounds = "error"` 越界校验 {#track-bounds}

三大核心定量轨带几何图层——`geom_track_area()`、`geom_track_bar()` 与 `geom_track_tile()`——均默认启用 `bounds = "error"`。如果滑窗脚本在取整时让最后一个窗口的右端轻微越过 `L`（例如在 `2686 bp` 质粒上算出了 `end = 2687`），ggchord 会立刻中止报错，而不会悄悄截断或把该窗口卷绕回起点 `1`。这道严格护栏能及时拦截差一错误以及 FASTA 版本不匹配的隐患。遇到报错时，应在数据准备阶段用 `pmin(end, L)` 修正窗口边界，而不是在下游强行掩盖越界。

## 为什么 `geom_track_bar()` 默认 `stat = "count"` 而预计算 GC% 必须写 `stat = "identity"` {#bar-stat-identity}

遵循标准 ggplot2 惯例，`geom_track_bar()` 默认采用 `stat = "count"` 以便直接统计离散区间的出现频次，而 `geom_track_area()` 与 `geom_track_tile()` 默认采用 `stat = "identity"`。每当你传入的是预先算好的滑窗指标（如 `GC%`、GC 偏斜度或测序深度）时，务必给 `geom_track_bar()` 显式写明 `stat = "identity"`；只要 `baseline` 非零（例如围绕 `baseline = 50` 绘制 GC 偏差），还要同时加上 `position = "identity"`。漏掉 `stat = "identity"` 会让柱高变成令人费解的计数而非真实的百分比。

## 使用 `axis_position` 与 `axis_sequences` 精确控制轨带数值轴位置 {#track-axis-position}

`layout_track()` 与 `add_track()` 都提供了 `axis_position` 与 `axis_sequences` 参数，让你能精准决定轨带数值轴的停靠位置。把定量轨带的 Y 轴明确安置在 `12` 点钟接缝或专门留出的径向空隙里，可以有效避免数值刻度与质粒对侧密集基因标签撞车。当质粒存在跨越起点 `1` 的长注释时，务必在最终导出尺寸下同时检查骨架内侧刻度与轨带自身的径向数值轴，确保两套刻度不会挤进同一个角度走廊。

## 将 `geom_track_tile()` 的连续热图色带与离散状态严格区分 {#tile-ramps}

瓦片轨带既适合展示连续保守性得分，也适合标记 `Core`、`Island`、`Mobile` 这类离散区段状态，但两种编码需要完全不同的标度策略。连续比值应当采用感知均匀的顺序或发散渐变，并在图例标题里写清中点与单位；离散瓦片则应选用克制的定性调色盘，颜色尽量控制在四到五种容易区分的色相之内。使用 `scale_for()` 将标度显式锁定在目标轨带 `id` 上，才能避免瓦片轨带的 `fill` 标度悄悄覆盖主骨架上的基因功能图例。

## 按最终印刷直径合理分配轨带 `thickness` 与 `gap` {#track-thickness-mm}

由于轨带的 `thickness` 与 `gap` 按物理毫米而非无量纲比例定义，同一段代码放在 `10 in` 海报尺寸上可能显得十分舒展，缩到 `3.5 in` 期刊单栏插图里却会瞬间拥挤不堪。最稳妥的习惯是先确定最终导出尺寸，再把主定量轨带的 `thickness` 预算控制在 `4–7 mm`、轨带间的 `gap` 控制在 `1.5–2.5 mm`，最后微调 `radius` 为外圈轨带留出充足余地。把物理毫米当成布局的硬通货，多张配图拼版时就能彻底告别盲目试错。
