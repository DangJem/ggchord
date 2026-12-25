较长的多序列比对很难在不把字母压成芝麻粒的前提下硬塞进一整行。**`layout_grid()`** 提供了一套清爽可逆的布局控制，涵盖行顺序、自动换行折块、行距与块距、跨块重复行名以及进化支分组——同时绝不改动底层比对对象的任何列号或残基。

## `layout_grid()` 完整签名与七参数职责 {#signature}

经直接核对 `man/layout_grid.Rd`，所有参数均带合理默认值，按需覆写即可：

| 参数名 | 默认值 | 控制内容 |
| --- | --- | --- |
| `order` | `NULL` | 用 `seq_id` 字符向量指定自上而下的行顺序 |
| `columns_per_line` | `NULL` | 每个换行块横向容纳的比对列数 |
| `gap` | `NULL` | 同一块内相邻序列行之间的垂直间距 |
| `block_gap` | `NULL` | 相邻换行块之间的垂直间距 |
| `repeat_labels` | `TRUE` | 是否在每个换行块左侧重复显示行标签 |
| `group_by` | `NULL` | 来自 `seq_groups(by = ..., order = ...)` 的行分组规则 |
| `group_gap` | `NULL` | 不同行分组之间额外插入的垂直间隔 |

## 调整行序、自动折块并对比 `repeat_labels` 开关 {#order-wrap}

在这段 `16` 列 DNA 比对上，`order = c("C", "A", "B")` 将含空位的序列 `C` 提至最顶行，`columns_per_line = 8, block_gap = 4` 则把比对工整拆成上下两段 `8` 列块。下面并排对比 **`repeat_labels = TRUE`**（左，适合行名较长或跨块追踪时）与 **`repeat_labels = FALSE`**（右，适合横向空间紧张的紧凑插图）：

{{example:grid-order-wrap}}

留意左右两图都严格保留了连续真实列号（第一块 `1..8`，第二块 `9..16`）。换行折块绝不会把列号重置回 `1`，确保正文里提到的每一个位点编号都能直接对照到图上的刻度。

## 用 `seq_groups()` 对序列行分组并挂载外侧括弧标签 {#groups}

跨物种或跨进化支比较蛋白质时，请把**命名字符向量**传给 **`seq_groups(by = clade_map, order = c("Primate", "Rodent"))`**（经 `R/` 源码核实：`seq_groups()` 接收 `by`、`order` 与 `orientation`，不接收 `data =` 参数！）。再配合 `group_gap = 2.0`、`geom_seq_group_label(side = "right", bracket = TRUE, angle = -90)` 与 `coord_grid(ratio = 1.0, clip = "off")`，右侧分组括号立刻干净利落：

{{example:grid-groups-gap}}

此时谱系特异性替换一眼可见：第 `4–5` 列在 `Primate`（`Hu1`/`Hu2`）中为 **`VE`**，在 `Rodent`（`Ms1`/`Ms2`）中整齐切换为 **`AD`**，底部 `geom_consensus()` 也诚实给出了平票符号 `+`！搭配 `angle = -90` 与 `plot.margin = margin(10, 44, 10, 10)`，竖排组名平行贴合括号、毫不含糊。

## 按印刷栏宽与演示尺寸合理挑选 `columns_per_line` {#wrap-rules}

| 目标导出宽度 | 推荐 `columns_per_line` | 实际视觉效果 |
| --- | --- | --- |
| 期刊单栏插图（`~3.5 in`） | `15`–`25` | 保证字母清晰不缩到 `6 pt` 以下 |
| 期刊双栏插图（`~7 in`） | `30`–`50` | 恰好对应旗舰图 `case-grid.R`（`30` 列 × `2` 块） |
| 宽屏汇报幻灯片（`~10–12 in`） | `45`–`70` | 呈现较宽结构域上下文，减少折行断口 |
| 纯色条带鸟瞰（`representation = "tile"`） | `100`–`300` | 一眼看清长距离空位与保守区块 |

## 协调行距 `gap`、块距 `block_gap` 与组距 `group_gap` {#gap-hierarchy}

为折行比对建立清晰的三级纵向节奏：组内行距 **`gap`** 保持紧凑（`0` 或极细边线），让相同残基形成连贯的纵向色柱；组间 **`group_gap`** 适度张开（`1.5–2.5` 个行高单位），清楚分隔进化支；而当每个折行块上方还挂着 `geom_logo()` 或保守性柱图时，请把 **`block_gap`** 拉宽到 `4–6` 个行高，防止上一块的刻度数字戳到下一块标识波峰。

## 调整 `order` 时 `geom_consensus()` 永远稳居每块底端 {#consensus-order}

使用 `layout_grid(order = ...)` 重排顺序时，只会移动真实生物序列行，派生的 `Consensus` 共有序列行会自动稳稳锚定在每个折行块最底部。你完全不必把 `"Consensus"` 写进 `order` 向量，调整行序也绝不会影响任何多数投票或列统计结果。

## `layout_grid()` 折行与分组排版的常见避坑指南 {#layout-pitfalls}

如果比对总长 `62` 列而你硬设 `columns_per_line = 30`，第三块就只会孤零零挂着短短 `2` 列。每当尾块不足 `5–8` 列时，不妨轻轻微调一下 `columns_per_line`（例如从 `30` 改成 `31`，瞬间得到 `2` 个整齐对称的整块！），整张图的平衡感会大幅提升。

## 搭配右侧括号时同步留足 `plot.margin` 与 `clip = "off"` {#bracket-gap-plan}

因为 `geom_seq_group_label(side = "right", bracket = TRUE)` 会把括号和旋转组名绘制在最右列外侧，务必搭配 `coord_grid(clip = "off")` 以及适中的右侧留白（如 `theme(plot.margin = margin(10, 44, 10, 10))`）。在左侧已有 `Hu1`、`Hu2` 等行名的情况下，将括号移至**右侧**能彻底避免文字打架。

## 把焦点参考序列放到 `order` 第一行提升阅读效率 {#focal-top}

无论是否开启点差模式（`3.8.5`），把野生型、人源同源蛋白或晶体结构模板放进 `order = c("Ref", ...)` 的第一行，都能为读者提供一个顺手的自上而下阅读锚点。下方各行的每一个缺失、插入或极端氨基酸替换都会立刻跃然纸上。

## `layout_grid()` 与 `seq_groups()` 常见报错排查 {#layout-troubleshoot}

- **`seq_groups()` 报错 `unused argument (data = ...)`：** 请直接把**命名字符向量**传给 `by`（如 `seq_groups(by = c(Hu1 = "Primate", ...), order = ...)`）。
- **右侧进化支组名被图片边缘切掉：** 在 `coord_grid()` 中设置 `clip = "off"` 并加宽 `plot.margin` 右边距（`margin(10, 44, 10, 10)`）。
- **横排组名压在自己的竖向括号线上：** 在 `geom_seq_group_label(side = "right", bracket = TRUE)` 中加入 `angle = -90`，使文字平行贴合括号。
- **折行块之间挤得太紧：** 只要叠了 `geom_logo()` 或顶部 `layout_track()`，就适当增大 `block_gap`（如从 `2` 调至 `5`）。

## 多行大型比对中保持左侧行名清晰可辨 {#readable-rows}

像 `gi|14150838|gb|AAK54648.1|AF37` 这样的冗长原始标题，还没画到第一个残基格就先吃掉半张纸宽！绘图前先在 R 里截短为清爽登录号或 `Species_Gene`（如 `AAK54648.1` 或 `Q9MBB1`，参考 `grid-from-fasta.R`），把舞台主角真正让给比对残基矩阵。

## 像旗舰图 `case-grid.R` 一样设计匀称的双折行块版面 {#two-block-design}

一段 `60` 列长的酶催化核心窗口在 `columns_per_line = 30` 下恰好对半折成 `30` 列的两层（`columns_per_line`）——既足够完整容纳一段二级结构螺旋，又能在 `7–9 in` 期刊栏宽里保住每个氨基酸清晰可读。排版论文终稿时，优先挑能整除总列数的折行宽度（如 `60 → 30 × 2`、`48 → 24 × 2`、`90 → 30 × 3`），最后一行便会与上方块整齐齐平。

## 什么时候关闭 `repeat_labels = FALSE` 反而更清爽 {#when-norep}

当比对折成 `4+` 块或包含 `15+` 条序列时，务必维持默认 `repeat_labels = TRUE`，以免读者看下面几块时忘记第七行是谁。相反，只有当序列极少（如 `grid-order-wrap` 的 `3` 条短序列）、仅仅折成 `2` 块且顺序一目了然时，关闭 `repeat_labels = FALSE` 才能在窄版面里省出宝贵横向空间。

## 让 `group_by` 行顺序严格贴合系统发育树聚类 {#group-phylo}

在 `seq_groups(by = clade_map, order = c("Primate", "Rodent"))` 中务必显式传入 `order` 顺序，不要依赖默认字母序。按“焦点内群 → 姐妹支 → 远缘外群”自上而下排布，能让共同衍生突变自然聚拢成整齐色块、进化支特异性空位一眼暴露，与论文中的系统发育树顺序完美呼应。

## 行距 `gap` 归零时复核长行名与基线字高 {#row-label-gap}

把 `gap` 保持在默认 `0` 能让单元格严丝合缝贴合，相同残基形成极具冲击力的纵向色柱。在常规 `4–12` 行以上（如 `15+` 行）的高密比对里，定稿前只需检查一眼左侧行名是否上下拥挤——若略显紧凑，轻轻把 `gap` 调到 `0.15` 行高或将 `base_size` 微降 `1 pt` 即可立刻舒展。

## 在多折行块比对中审慎平衡 `group_gap` 与 `block_gap` {#group-gap-wrap}

同时启用 `columns_per_line` 折行与 `group_by` 行分组时，请务必让 **`block_gap` 明显大于 `group_gap`**（例如 `group_gap = 1.5`、`block_gap = 5.0`）。清晰的留白比例能确保读者绝不会把“折行缝隙（`col 30 → col 31`）”误当成同一块内部的进化支分界线！

## 同时挂 `geom_logo()` 与顶部轨带时提前预留 `block_gap` {#wrap-with-logo}

在多块折行图上，每个换行块都会贴心地自动挂上对应的 `geom_logo()` 与顶部定量轨带，方便读者就近对照残基与保守度。两者同时叠加时一定要给 `block_gap` 留足余量——定稿前重点检查上一块底部的列号刻度（`1, 10, 20, 30`）是否会擦碰下一块最高的 logo 字母顶端。

## 规划长蛋白家族折行块数的实用取舍 {#block-count-tip}

一段 `150` 列的比对按 `columns_per_line = 30` 折行会产生 `5` 块，非常适合竖版整页插图（`8 × 10 in`）；但放在横向幻灯片里会偏高。汇报场景可将 `columns_per_line` 调宽至 `50`（恰好 `3` 行）并导出宽屏尺寸（`11 × 6 in`），保证全场观众一眼看清。

## 保持 `group_by` 分组向量与 `order` 无冲突协同 {#sync-group-order}

当 `layout_grid()` 同时传入 `order` 与 `group_by` 时，`group_by` 负责宏观进化支分块，而 `order` 负责梳理组内成员先后顺序。核查 `order` 中的每条序列 ID 都已在 `group_by` 中明确归类，避免出现意外孤立的尾行。

## 叠加注释前先检查基础折行网格 {#layout-pre-overlay}

在继续叠加 `geom_logo()`、四侧轨带或基序框之前，先在纯残基网格上确认行序、`columns_per_line`、`group_gap` 与右侧括弧间距——趁早调匀折行块，后续所有叠加层都会自然贴合。
