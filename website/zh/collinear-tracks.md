当定量信号——GC 含量、测序深度、保守性评分或编码密度——直接贴合在每条平直基因组行的上下两侧时，共线性图的信息密度与说服力会立刻跃升。在 `ggchord` 中，**`layout_track()`** 在 `coord_collinear()` 与 `coord_chord()` 下的语法完全一致：先声明一次轨带，再按 `track = "<id>"` 绑定 `geom_track_*()` 图层，并用 **`scale_for(..., tracks = "<id>")`** 严格隔离每条轨带的 Y 轴标度。

核心原则依旧清晰：**物理轨带高度（`mm`）与数据纵轴范围彻底解耦**——只要多行共享同一套 `0..10` 标度，读者就能跨行直接按垂直高度对比强弱，不受分子全长或 `thickness` 取值影响。

## 在同一线性轨带中叠加面积与折线 {#area-line}

先用 `layout_track(id = "signal", side = "positive", thickness = 10, gap = 2.5, axis_position = "start")` 声明一次 `"signal"` 轨带，再让 `geom_track_area()` 与 `geom_track_line()` 同时指向 `track = "signal"`：

{{example:collinear-track-area-line}}

直接对照成图核验两点：

- **`thickness = 10`（物理高度）对比 `limits = c(0, 10)`（数据范围）：** **A** 行的峰值 `8` 与 **B** 行的峰值 `7` 可按垂直高度直接对比。
- **`axis_position = "start"`：** 在每行左端挂接一根简洁的局部 Y 轴。注意 `axis_position` 接受 `"start"`、`"end"` 或 `"both"`——若想彻底隐藏某条轨带的纵轴，请在 `scale_for(scale_y_continuous(..., guide = "none"), tracks = "<id>")` 中传入 `guide = "none"`。

## 上方叠基线 GC 柱形，下方贴离散热图色带 {#bar-tile}

同一水平行的上下两侧可以同时挂载相互独立的轨带。下例在上方 `"gc"` 轨（`side = "positive"`，`gap = 4.5` 以干净越过刻度数字！）用 **`geom_track_bar(stat = "identity", position = "identity", baseline = 50)`** 绘制相对 `50%` 基线的 GC 含量，同时在下方 `"class"` 轨（`side = "negative"`）用 **`geom_track_tile(bounds = "clip")`** 绘制分类热图条带：

{{example:collinear-track-bar-tile}}

牢记此处展示的三条核心契约规则：

1. **非零基线必须指定 `position = "identity"`：** 只要 `baseline` 不等于 `0`（如 GC% 的 `baseline = 50`），就必须显式传入 `position = "identity"`，并确保轨带 Y 轴 `limits`（`c(35, 70)`）包含 `50`。
2. **用 `bounds = "clip"` 显式处理边界分箱：** `geom_track_tile()` 默认使用 `bounds = "error"` 防止越界分箱被静默忽略；传入 `bounds = "clip"` 可在 `1` 与 `L` 端点整齐裁切。
3. **用 `scale_for()` 隔离 Y 轴与填色标度：** 传入 `layers = NULL, tracks = "class"` 可将 `"Class"` 图例严格限定在下方色块轨带，不波及连带或上方 GC 柱形。

## 用分箱统计从原始区间直接计算覆盖度 {#coverage}

当手头只有原始测序读段、基因注释或重复区间表（`seq_id`、`start`、`end`），还未预先算好分箱数值时，直接交给 **`stat_coverage()`** 即可在源坐标上精确计算分箱深度或覆盖比例：

{{example:collinear-track-coverage}}

映射 `y = ggplot2::after_stat(mean_depth)` 会绘制每个 `20 bp` 窗口内的平均重叠深度（省略 `y` 时默认绘制 `0..1` 覆盖比例）。零记录的已登记参考在 `empty_domain = "zero"` 下透明呈 `0` 值（或按 `"na"` / `"drop"` 处理为缺测或省略）。

## 综合实战：真实噬菌体同源连带与 CDS 覆盖曲线 {#real-multitrack}

将同源连带与定量轨带整合到三条完整噬菌体基因组（`MT108731.1`、`MT118296.1`、`OQ646790.1`）上：半透明 BLAST 连带（`identity_pct >= 85`）在行间穿行，上方 `5,000 bp` 分箱的 **`stat_coverage()`** 轨带同步汇总 CDS 密度（且自动随 `OQ646790.1` 的反向展示一起翻转！）：

{{example:collinear-real-multitrack}}

## 九种 `geom_track_*()` 线性轨带几何速查 {#track-reference}

| 轨带几何 | 必填位置映射 | 最适用信号类型 |
| --- | --- | --- |
| `geom_track_point()` | `seq_id`、`pos`、`y` | 稀疏评分、SNP、基序命中 |
| `geom_track_line()` | `seq_id`、`pos`、`y` | 平滑连续曲线（GC%、保守性） |
| `geom_track_path()` | `seq_id`、`pos`、`y` | 按记录顺序连线而不按 `pos` 排序 |
| `geom_track_step()` | `seq_id`、`pos`、`y` | 分段常数分箱与 CNV 水平 |
| `geom_track_col()` | `seq_id`、`pos`、`y` | 锚定零基线的幅值柱 |
| `geom_track_bar()` | `seq_id`、`pos`、`y` | 围绕自定义 `baseline` 的双向柱（需 `position = "identity"`） |
| `geom_track_area()` | `seq_id`、`pos`、`y` | 阴影深度、密度或覆盖度带 |
| `geom_track_tile()` | `seq_id`、`pos`、`y`（如 `0.5`）、`fill` | 紧凑热图或离散状态条带 |
| `geom_track_interval()` | `seq_id`、`start`、`end`、`y`（或 `ymin`/`ymax`） | 不等宽评分区块或窗口 |

## 缺测表达、多轨堆叠与 `binwidth` 实战准则 {#track-pitfalls}

在多条对齐基因组上叠加定量曲线时，以下四项清醒的抉择能挡掉绝大多数科研误读：

1. **用 `NA` 保留缺测缺口，绝不擅自补零：** 若深度表或甲基化表在组装缺口或重复区没有观测值，请保留 `NA`。`geom_track_line()` 与 `geom_track_area()` 会在 `NA` 处自然断开，让读者一眼区分“未检测”与“真实为零”。
2. **按基因组全长匹配 `binwidth`：** 使用 `stat_coverage(binwidth = ...)` 时，每行大致落入 `15–60` 个分箱最耐看。`50 kb` 噬菌体取 `binwidth = 1000`–`5000` 能清晰勾勒密度起伏；`500 bp` 放大窗口则应将 `binwidth` 下调至 `20–50`。
3. **同侧多轨按声明顺序自内向外堆叠：** 在同一 `side`（`side = "positive"`）依次声明 `"gc"` 与 `"depth"` 时，`"depth"` 会自动排在 `"gc"` 上方，各自占用独立的物理 `thickness` 与 `gap`。务必用 `scale_for(..., tracks = "<id>")` 隔离每条轨带的 Y 标度，防止 `0..1` 覆盖度标度压扁 `35..70%` GC 轴。
4. **把高饱和对比色留给最核心的那一条轨带：** 主定量轨（如相对 `50%` 波动的 GC% 或离散分类热图）可使用醒目的发散或分类配色，辅助深度或覆盖度轨则保持沉稳的灰蓝、青灰或暖灰，保证整幅图在学术海报距离下依然主次分明。

## 何时选 `geom_track_bar()`，何时选 `geom_track_col()` {#bar-vs-col}

- 测序深度、读段计数、覆盖比例（`0..1`）等非负量，一律使用零基线的 **`geom_track_col()`**。
- 围绕自然参考中心上下波动的指标——如 `50%` GC 含量、零值 GC 偏斜或 log2 倍数变化 `0`——使用 **`geom_track_bar(stat = "identity", position = "identity", baseline = ...)`**，并确保 `scale_y_continuous(limits = ...)` 包含 `baseline` 本身。

## 叠加轨带时合理预留行间距 `gap` {#track-budget}

每新增一条 `layout_track()` 都会沿垂直方向额外占用 `thickness + gap` 的物理毫米高度。如果某行上方挂着 `10 mm` 高的 GC 轨，下方又承载行间连带，请把这部分高度计入 `layout_sequences(gap = ...)`（例如设在 `gap = 24`–`30 mm`），确保相邻行与纵轴标题互不碰擦。若需把四基因组加定量轨压缩到 `120 mm` 高的紧凑期刊图中，建议将每轨 `thickness` 调至 `6–7 mm`、`gap` 收至 `1.5–2 mm`，让行间同源连带依旧占据充裕视觉分量。

## 核验反向行、显示窗口与多轨带纵轴可读性 {#track-qa}

当某条线性行经 `layout_sequences(orientation = -1)` 翻转，或经 `windows` 截取局部窗口时，`ggchord` 会让挂载在该行上的所有定量轨带与骨架完全同步重投影——这意味着 `42,000 bp` 处的 GC 峰始终精确对齐在 `42,000` 刻度与对应基因上方，绝不需要手工翻转轨带数据表。正是这一机制保证了多轨共线性图在反复调优布局后依然保持严格的科学真实性。

定稿前建议在导出 PDF 上快速复核三项细节：

1. **检查 `axis_position` 是否与行名碰擦：** 若左端 `"start"` 纵轴文字贴近 `geom_seq_label()`，只需将行名向左再推 `offset_along = -8`，或将纵轴改挂到右端 `axis_position = "end"`。
2. **明确 `stat_coverage()` 的 `empty_domain` 语义：** 若将注释齐全的参考基因组与尚未注释的新组装重叠群并排展示，且“零记录”意味着未检测而非真实零编码密度，请显式指定 `empty_domain = "na"`。
3. **跨行可比的轨带务必显式锁定 `limits`：** 只要希望读者直接按高度比较不同行的 `geom_track_area()` 信号强弱，就一定要在 `scale_for(..., tracks = "<id>")` 中写明统一的 `limits = c(0, ...)`，绝不要让各行各自按极值自动缩放而误导视觉判断。

## 准备干净的外部定量信号表与参考均值线 {#track-inputs}

`ggchord` 刻意将文件解析排除在 `geom_track_*()` 图层之外。处理真实的 GC%、测序深度或保守性轨带时，请在上游用规范读取器（如 `read_bedgraph()` / `read_bigwig()`）读入或使用 `dplyr` 完成滑窗统计，核对所有坐标均落在 `1..L` 范围内（或在 `geom_track_tile()` 上显式声明 `bounds = "clip"`），并完整保留 `seq_id` 版本后缀。由于每条轨带只通过 `seq_id` 与 `track = "<id>"` 绑定参考域，你完全不必在绘图前强行把不同长度的基因组插值重采样到同一张假网格里。

### 用 `geom_track_area()` 与参考基线突出异常区段

在多菌株间对比 GC 含量或测序深度时，提供清晰的数值参照锚点（如 GC% 的 `baseline = 50`）能带来立竿见影的视觉辨识度——低 GC 的富 AT 毒力岛（`< 45%`）与高 GC 的外源水平转移插入区（`> 60%`）会瞬间跃然纸上，即便缩放在补充材料单栏图里也一目了然。结合 `geom_track_tile()` 的离散分类状态条带，读者还能同步对照每个异常波峰是否精准落入可移动元件或前噬菌体区段，从而把“序列共线性”、“基因功能”与“理化组成信号”有机统一在同一套严格对齐的物理坐标框架之下，帮助你在单一图幅内同时完成跨物种结构对比与局部异常区段筛查，大幅减少读者在多张补充图之间反复翻页对照的负担。最终定稿多轨图时请优先导出为矢量 PDF，确保细密刻度线与平滑波峰轮廓在任意缩放倍率下都锐利无锯齿。
