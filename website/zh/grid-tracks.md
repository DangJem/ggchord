不同于只有 `positive`/`negative` 两侧的共线性轨带或 `outside`/`inside` 两圈的环形轨带，**`coord_grid()` 支持在比对矩阵的上下左右全部四个方向挂载轨带**：**`"top"`**、**`"bottom"`**、**`"left"`** 与 **`"right"`**——让序列网格图瞬间升级为多维度综合注释看板。

## 顶部列占用率柱状轨带与底部离散基序色条 {#top-bottom}

经直接核对 `R/grid-track.R` 源码，**列轨带**（`side = "top"` 或 `"bottom"`）必须映射 **`pos`**（对应比对 `column`）与 **`y`**。下图在 DNA 矩阵上方挂载 `top_occ` 占用率柱状轨带（`0–100%`），下方挂载 `bot_reg` 离散区段色条（`EcoRI site`、`Spacer`、`Core`），并用 `scale_for(..., tracks = ...)` 让上下两条轨带各自保持独立 Y 轴与图例：

{{example:grid-top-bottom-tracks}}

留意一个实跑捕获的实用细节：**`geom_track_tile()` 除 `pos` 与 `fill` 外还必须显式传入 `y = 1`**（或其他常量高度）！再配合 `scale_for(scale_y_continuous(NULL, breaks = NULL), tracks = "bot_reg")`，即可把单行色块条带上多余的 Y 刻度隐藏得干干净净。

## 左侧空位百分比与右侧非空位长度行轨带 {#left-right}

再看左右两侧！**`row` 轨带**（`side = "left"` 或 `"right"`）专门用来展示 `alignment_statistics(aln, margin = "row")` 算出的单序列指标。经 `R/grid-track.R` 实测核实，**行轨带必须映射 `seq_id`（切勿写成 `row_id`！）与 `y`**：

{{example:grid-left-right-tracks}}

左右两排横向条形图的信息密度极高：`S4` 含 `2` 处空位（左侧 `13.3%` 红条、右侧较短 `13` 碱基），`S2` 含 `1` 处空位（左 `6.7%`、右 `14`），无空位的 `S1` 与 `S3` 则拉满 `15` 碱基、左侧干干净净零缺口！

## 网格图三类轨带作用域的精确映射契约 {#track-contract}

| 轨带类型 | 允许的 `side` 取值 | 必选 `aes()` 角色 |
| --- | --- | --- |
| 列轨带 | `"top"`、`"bottom"` | `pos`、`y`（可选 `fill` / `colour`） |
| 行轨带 | `"left"`、`"right"` | `seq_id`、`y`（不可写 `row_id`！） |
| 单元格轨带 | 网格内叠加 | `seq_id`、`pos`、`y` |

## 四侧网格轨带的常见报错排查 {#tracks-troubleshoot}

- **左右行轨带报错 `unsupported role row_id`：** 将 `aes(row_id = row_id, ...)` 改为 **`aes(seq_id = seq_id, ...)`**。
- **`geom_track_tile()` 报错 `Track input: missing required mapping: y`：** 补充常量列 `y = 1` 并映射 `aes(pos = pos, y = y, fill = region)`。
- **报错 `choose top, bottom, left or right for a grid`：** 在 `coord_grid()` 中不要传入 `"positive"`/`"negative"` 或 `"outside"`/`"inside"`。
- **底部离散条带覆盖了比对矩阵配色：** 把 `scale_fill_manual()` 包裹进 `scale_for(..., tracks = "bot_reg")`。

## 为什么四侧轨带能把序列网格升级为完整诊断看板 {#four-side-why}

想一想审稿人打开任何一张多序列比对图时最常问的四个问题：*哪些列最保守？*（**`side = "top"`**）、*这几列对应什么功能基序或结构域？*（**`side = "bottom"`**）、*哪条序列空位比例过高？*（**`side = "left"`**）、*每条序列剔除空位后的真实长度是多少？*（**`side = "right"`**）。`layout_track()` 原生打通四条边，无需手动拼图即可在一幅网格里同时回答这四个核心问题。

## 在四侧轨带上用 `scale_for()` 严密隔离各条独立标度 {#grid-scale-isolation}

只要同一张网格图上同时挂载了多条定量轨带——例如`"top"` 上的 `Occ (%)`（`0..100`）、`"left"` 上的 `Gap %`（`0..25`、即 `0..25%`）与 `"right"` 上的 `Bases`（`0..16`、`0..16`）（参考 `grid-left-right-tracks.R`）——**每条轨带都必须拥有唯一 `id` 与独立的 `scale_for(..., tracks = "...")`**。若省略作用域，一条全局 `scale_y_continuous(limits = c(0, 100))` 会瞬间把小量程空位条压成几乎看不见的细线！

## 在 `side = "bottom"` 优雅绘制单行功能区段色条 {#bottom-tile-strip}

细看 `grid-top-bottom-tracks.png` 底部的紧凑色条：通过 `thickness = 6`、`gap = 2`、在 `geom_track_tile(aes(pos = pos, y = y, fill = region))` 中补齐常量 `y = 1` 并用 `scale_for(scale_y_continuous(NULL, breaks = NULL), tracks = "bot_reg")` 隐去多余 Y 刻度，即可在列号上方绘出 `EcoRI site`、`Spacer` 与 `Core` 功能域标签条。

## 牢记行轨带最容易踩的坑：必须映射 `seq_id` 而非 `row_id` {#seqid-not-rowid}

由于 `alignment_statistics(aln, margin = "row")` 同时包含 `seq_id` 与 `row_id` 两列，很多人写左右行轨带时会顺手写出 `aes(row_id = row_id, y = nongap)`，结果直接触发报错 `unsupported role row_id`。经 `R/grid-track.R` 源码核实，让 `ggchord` 在 `"left"` 与 `"right"` 行轨带上**必须映射 `aes(seq_id = seq_id, y = ...)`**！

## 合理控制 `thickness` 与 `gap` 让四侧轨带匀称协调 {#combine-four-sides}

由于所有轨带厚度均以物理毫米定义，建议把顶部保守度柱轨控制在 `10–14 mm`、底部离散基序条控制在纤巧的 `5–8 mm`、左右两侧质控条形图控制在 `12–18 mm`，并在轨带与矩阵之间保留 `gap = 2–3 mm` 干净间距，避免深色方框边框与柱条粘连。

## 在同一侧堆叠多条轨带时通过声明顺序自然排布 {#stack-same-side}

如果想在比对矩阵上方同时叠放 `occupancy`（`0–100%`）与香农 `conservation`（`0–100%`）两条 `geom_track_col()` 轨带，只需在 `side = "top"` 上分别声明两个带唯一 `id`（如 `"occ"`、`"cons"`）的 `layout_track()`，并用 `track = ...` 与 `scale_for()` 分别绑定，两条轨带便会秩序井然地分层排布。

## 在 `geom_track_col()`、`geom_track_area()` 与 `geom_track_tile()` 间选型 {#grid-track-geoms}

按离散列语义挑选最佳几何：**`geom_track_col()`** 最适合逐列占用率、香农保守度与单行长度/空位条（离散竖柱与矩阵单元格严丝合缝对应）；**`geom_track_tile()`** 最适合催化位点色条、二级结构状态（`H`/`E`/`C`）或外显子边界；而 **`geom_track_area()`** 则适合 `100+` 列的宽范围滑窗平滑曲线。

## 搭配离散瓦片轨带时提前预留右侧图例宽度 {#track-legend-place}

留意 `grid-top-bottom-tracks.png` 右侧清爽的 `Region` 图例（`Core`、`EcoRI site`、`Spacer`）——正是因为 `scale_fill_residue(..., guide = "none")` 隐去了冗余的碱基图例，图例区才如此干练！挂载离散瓦片轨带时记得适当放宽 `ggsave()` 宽度，让图例拥有舒展呼吸空间。

## 用 `alignment_statistics()` 与 `dplyr` 干净准备行轨带表 {#row-track-prep}

准备 `side = "left"` 与 `side = "right"` 行轨带只需一行调用：`row_stats <- alignment_statistics(aln, margin = "row")`。这一张表同时备齐 `seq_id`、`n_nongap`、`n_gap`、`gap_fraction`、`occupancy` 与 `entropy`，直接接入 `geom_track_col()` 即可，完全无需手写 `nchar(gsub(...))` 字符计数循环！给坐标轴标 `Gap %` 时记得把 `gap_fraction` 乘以 `100`。

## 理解 `side = "left"` 轨带向左外推的直觉方向 {#left-bars-dir}

仔细看 `grid-left-right-tracks.png`：`side = "left"` 上 `Gap %` 零基线贴紧比对序列并向左伸向 `20%`；`side = "right"` 上 `Bases` 零基线贴紧右沿并向右伸向 `15`。这种向外对称扩张的设计极其符合直觉，也让中央的残基矩阵保持绝对纯净。

## 在宽幅比对列轨带上选用 `geom_track_point()` 或 `geom_track_line()` {#grid-track-points}

当比对列数超过 `60–100` 列时，密密麻麻的竖柱会显得沉重压抑。此时把 `side = "top"` 里的 `geom_track_col()` 换成 `geom_track_line()` 或 `geom_track_point()`，用来展示滑窗亲疏水性或无序倾向预测曲线，顶部视觉会立刻变得轻盈通透。

## 在折行比对中像 `case-grid.R` 一样每块自动重复底部色条 {#wrap-bottom-track}

当 `layout_grid(columns_per_line = 30)` 把 `60` 列比对折成两段时，每条 `side = "top"` 与 `side = "bottom"` 轨带都会自动精准切分到对应折行块（第 `1` 块显示 `1..30` 列，第 `2` 块显示 `31..60` 列）！你只需声明一次 `layout_track("motif", side = "bottom", ...)`，`ggchord` 就会在每一段下方整齐挂上对应的催化位点色条。

## 合理设置左右行轨带的数值上下限避免夸大微小差异 {#lr-limits}

在 `grid-left-right-tracks.png` 中，显式给右侧 `Bases` 设定 `limits = c(0, 16)`、给左侧 `Gap %` 设定 `limits = c(0, 25)`，确保每根条形图都从诚实的零基线起步！切忌给长度或空位柱轨设置非零下限（例如 `limits = c(12, 16)`），否则 `1` 个碱基的小差异会被夸大成仿佛缩水了一大半的假象。

## 记得用 `scale_for()` 同时隔离 `y` 轴标度与 `fill` 配色标度 {#both-y-and-fill}

在同时挂载 `geom_track_col()` 数值柱轨与 `geom_track_tile()` 离散色条时，务必把 **`scale_y_continuous(...)` 和 `scale_fill_*()` 两者**都分别包进 `scale_for(..., tracks = "...")`！只要漏包一个 `scale_for()`，后写的标度就会串扰到其他轨带甚至覆盖整张残基矩阵。

## 导出四侧轨带综合图时留足外沿余量防止标题切边 {#four-side-margin}

四条边同时挂满轨带时，最外圈的轴标题（`Gap %`、`Bases`、`Occ (%)`）离矩阵中心较远。定稿前按真实尺寸导出 PDF 并以 `100%` 比例逐一检查 `top`、`bottom`、`left`、`right` 四边——只要给 `ggsave()` 略增 `+0.5 in` 画布宽或把某条轨带 `thickness` 收窄 `2 mm`，就能确保全部文字安稳留在页框之内。

## 均衡分配四侧轨带厚度防止中心网格被过度挤压 {#four-side-balance}

在一张同时挂满 `top`、`bottom`、`left`、`right` 四条轨带的 `15` 列紧凑网格里，务必把单条边际轨带的厚度控制在适中范围（`6–14 mm`），确保中央核心比对矩阵始终稳居视觉主体地位。

## 搭配 `side = "left"` 行轨带时留意左侧行名间距 {#left-track-labels}

当 `side = "left"` 空位轨带夹在左侧行名与第 `1` 列之间时，留意 `gap`（`2–3 mm`）是否让 `S1..S4` 序列名与红条基线之间留有舒适呼吸缝。

## 折行网格中精简 `top` 轨带 Y 轴标题 {#top-track-wrap-title}

在两到三段折行的多块比对图里，尽量把顶部轨带 Y 轴标题写得短小精悍（如 `Cons. (%)` 或 `Occ (%)`，而非 `Column non-gap sequence occupancy percentage (%)`），避免过长纵轴文字把各块左侧拉得拥挤不堪。

## 在外挂轨带轴标题中写清真实物理单位 {#flank-units}

在每条外挂轨带的轴标题中清晰写明单位（如 `Occ (%)`、`Gap (%)`、`Bases`），避免读者在快速扫读左右与上下条形图时混淆相对百分比与绝对计数。

## 确认折行块与列轨带在导出稿中严丝合缝对齐 {#wrap-flank-sync}

用 `columns_per_line` 将比对折成两段后，目测核对每一根 `top` 与 `bottom` 柱条是否仍严格居中对齐下方对应残基格，确保毫无横向偏移。
