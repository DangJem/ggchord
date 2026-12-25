一张桑基双列图究竟显得拥挤局促还是舒展大气，取决于四个物理间距控制项：**`column_gap`**（`coord_sankey()` 中镜像双列之间的走廊净宽）、**`curvature`**（`coord_sankey()` 中双列骨架的统一轻柔曲率）、**`gap`**（`layout_sequences()` 中列内相邻序列间距），以及 **`group_gap`**（在 `layout_sequences()` 中与 `seq_groups()` 搭配的支系间额外间距）。所有间距均以**物理毫米（`mm`）**度量，因此在 PNG、PDF 与 SVG 三种导出格式下比例保持完全稳定。

## 用 `column_gap` 调节中央流带走廊净宽 {#column-gap}

在 `coord_sankey()` 中，**`column_gap`** 接收单个正数标量（单位：**毫米 `mm`**，留空 `NULL` 时自动计算）。下面在同一组两序列比较上并排对照 `column_gap = 14 mm`、`28 mm` 与 `46 mm`：

{{example:sankey-column-gap}}

一眼就能读出三种走廊宽度的视觉权衡：

1. **紧凑走廊（`14 mm`，左图）：** 在窄单栏期刊版面或多面板对比网格中非常省宽，但会把斜跨连接（`A → B`）挤压成陡峭的竖向 S 弯，中央段显得紧贴拥挤。
2. **均衡走廊（`28 mm`，中图）：** 让两条平行同源流带从出发端到抵达端始终舒展分离，平滑的 S 形曲线顺畅引导视线从左侧查询列 **A** 滑向右侧目标列 **B**。
3. **开阔走廊（`46 mm`，右图）：** 为交叉命中、自身重复、箭头尖端（`tip = "to"`）以及半透明叠层（`alpha = 0.45–0.55`）留出最充裕的呼吸空间。像四基因组旗舰案例 `case-sankey.R`（`12 × 16 in`）就把 `column_gap = 145` 拉宽，让 10 条流带舒展扇开、外侧 CDS 标签安心停靠两翼。

务必记住一条画布物理上限：**走廊宽加上左右两翼外延标签总宽必须装得进导出画布！** 在 `10 in` 三栏拼图（每个子面板仅约 `84 mm` 宽）里若强塞 `column_gap = 80 mm`，镜像标签根本没有立足之地，程序会直接报出未放置标注错误——按面板宽度比例选取 `column_gap`（多面板 `14–46 mm`、常规 `8 in` 单图 `45–70 mm`、`12 in` 整页旗舰图 `120–150 mm`；按宽度合理设 `column_gap` ）即可彻底避坑。

## 用 `curvature` 让镜像双列骨架轻柔弯曲 {#curvature}

标准桑基图采用笔直竖线（`curvature = 0`）。但若想营造更具雕塑感的流动轮廓，或者为外侧拥挤注释腾出弧线视觉缓冲，**`coord_sankey(curvature = ...)`** 可以把镜像双列同步弯成柔和圆弧，并让自动刻度文字沿可见切线方向同步旋转！并排对比 `curvature = -0.22`、`0` 与 `0.22`：

{{example:sankey-curvature-spectrum}}

细看 `ggchord` 在弯曲双列上表现出的细腻几何处理：

- **左图（`curvature = -0.22`）：** 双列骨架优雅地向左微弓（查询侧面向走廊呈凹面），为斜向流带提供了更宽裕的曲率半径，同时 `1`、`100`、`90` 等刻度线与文字依然严丝合缝垂直于局部切线。
- **中图（`curvature = 0`）：** 严格笔直的竖向标尺最便于读者左右水平对照精确碱基位置，适合定量核对坐标。
- **右图（`curvature = 0.22`）：** 双列对称向右微弓，形成利落一致的动感韵律。注意流带两端会自动严密贴合弯曲骨架边界，毫无悬空缝隙或溢出！

正式科研发表中建议把 `curvature` 控制在克制的 **`-0.20` 至 `0.20`** 之间：弯曲过猛不仅会在上下两端挤压 `column_gap` 净宽，还会降低快速读数的效率。同时也请区分两处同名参数：`coord_sankey(curvature = ...)` 弯曲的是**镜像序列骨架本身**，而 `geom_link_ribbon(curvature = ...)` 调整的仅仅是**连接流带**在两条直线骨架间的贝塞尔弧度。

## 用 `layout_sequences(gap, group_gap)` 将序列按支系分组 {#groups}

当四条病毒基因组明确分属两个演化支系（**Clade A**：`A1`、`A2`；**Clade B**：`B1`、`B2`）时，等距竖排会错误暗示相邻间隔地位等同。把 **`group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B"))`** 与紧凑的组内 **`gap = 6`**、宽阔的组间 **`group_gap = 22`** 搭配起来，就能在**双列两侧同步**把空白间距转化为清晰的谱系层次：

{{example:sankey-groups-gap}}

核验 `seq_groups()` 在 `coord_sankey()` 上的三项优点：

1. **双列严格镜像对称留白：** 由于左右两侧均把 `A1`/`A2` 紧贴（`6 mm`）、把 `A2`/`B1` 拉开（`22 mm`），横向水平自身连接依然严丝合缝正对中央走廊。
2. **支系着色强化视觉归类：** 在 `geom_seq_arrow()` 上映射 `aes(colour = clade)`，统一用 `colour` 青绿标示 `A1`/`A2`、用赤陶橙标示 `B1`/`B2`，组内与跨组流向一眼可辨。
3. **增大 `gap` 同时保护外挂轨带：** 后续往桑基图上挂载 `layout_track()` 定量轨带（见 `3.5.10`）时，把 `layout_sequences(gap = 18–22)` 略微调高，就能防止上方序列的轨带小轴（如 `"GC%"` 或 `"CDS cov"`）撞上下方序列的起点。

## 桑基图间距参数归属速查表 {#spacing-table}

| 控制参数 | 所属函数 | 单位 | 作用对象 |
| --- | --- | :---: | --- |
| `column_gap` | `coord_sankey()` | 正数标量（`mm`） | 镜像查询列与目标列之间的走廊净宽 |
| `curvature` | `coord_sankey()` | 有符号数值标量 | 双列骨架的统一圆弧弯曲幅度 |
| `gap` | `layout_sequences()` | `mm`（标量或命名向量） | 列内相邻序列之间的纵向间距 |
| `group_by`, `group_gap` | `layout_sequences()` | `seq_groups(...)` / `mm` | 仅在不同支系之间叠加的额外留白 |
| `segment_gap` | *`coord_sankey()` 不支持* | — | 同行多段碎片布局属于 `coord_collinear()` |

## 不同画幅宽度下的走廊经验比例 {#sizing-guide}

对于两翼都带标签的竖向 `axis = "y"` 桑基图，一个屡试不爽的起步经验是给 `column_gap` 留出**面板总宽的大约三分之一**（`160 mm` 常规图取 `~35–45 mm`，`300 mm` 旗舰图取 `~120–145 mm`）；留足外侧 `column_gap` 余量。如果同时挂载了**外翼基因长描述（如 `case-sankey.R`）**或**外挂定量轨带（`layout_track()`）**，请克制走廊宽度，确保左右两翼各保有 `25–35%` 的安全排版空间！

## 拥挤走廊与轨带碰撞快速排查 {#spacing-troubleshoot}

- **报错 `annotation request(s) unplaced (canvas_boundary)`：** `column_gap` 相对导出宽度过大，挤占了外翼标签空间。请调小 `column_gap` 或增大 `ggsave(..., width = ...)`。
- **报错 `Tracks on different display rows overlap`：** 调高 `layout_sequences(gap = ...)`（如从 `12` 调至 `20 mm`），或适度收窄 `layout_track()` 的 `thickness` 与 `gap`。
- **报错 `Unsupported layout parameter for sankey: segment_gap`：** 从 `coord_collinear()` 迁移到 `coord_sankey()` 时须删除 `segment_gap`；每个窗口行在桑基图里独立成为一个镜像槽位。
- **走廊过窄导致斜向流带被挤扁：** 略微加大 `column_gap`（`+10` 至 `+20 mm`）；若画幅本身扁平宽阔，也可考虑改用 `axis = "x"`。
- **强弯曲骨架（`|curvature| > 0.30`）上刻度挤碰：** 将 `|curvature|` 收回到 `0.10–0.20`，并对照 `orientation = "parallel"` 与 `"perpendicular"`（见 `3.5.4`）。

## 在密集视图中理解 `column_gap`、`curvature` 与 `alpha` 的协同效应 {#dense-corridor}

当一张四基因组桑基图需要在中央走廊里同时穿行 `10–25` 条交叉流带时，适度拉宽 `column_gap` 绝不只是让 S 曲线更好看——它能**从几何上拉开交叉夹角，让读者精准追踪每条独立轨迹**。在仅 `18 mm` 宽的窄走廊里，两条交叉同源带会在将近一半的行程上叠在一起，半透明颜色立刻混浊发灰；而在开阔的 `60–145 mm` 走廊里（搭配 `alpha = 0.33–0.50` 与纤细的 `0.25–0.30 mm` 描边），每处交汇都会收束成一个利落小菱形，两条流带从出发到落地全程清晰可辨！

## 将弯曲骨架（`curvature`）与 `avoid = "smooth"` 及轨带安心联用 {#curved-rails-notes}

因为 `ggchord` 通过完全统一的弯轨投影器（`ggchord_sankey_points()`）驱动连带、基因箭头、刻度与定量轨带，即便设置轻柔的 `coord_sankey(curvature = 0.12)`，所有附属图层与弯曲骨架之间也**丝毫不会发生错位**：外挂轨带紧贴弯弧边缘展开，`geom_gene()` 箭头顺着局部切线自然伏贴，`geom_link_ribbon(avoid = "smooth")` 则沿弯轨法向精准雕出避让领口。正式定稿前只需在 PDF 100% 缩放下检查一下上下两端（`pos = 1` 与 `pos = L`），确认弯曲端点与标题、轨带 Y 轴及相邻序列名之间仍保留舒适留白即可。

## 何时在单列内部使用逐序列 `gap` 留白 {#per-seq-gap}

别忘了 `layout_sequences(gap = ...)` 既接受**单一统一标量（`mm`）**，也接受**按 `seq_id` 命名的向量**——当某一条挂着高挑 GC% 轨带的染色体需要下方多留 `24 mm` 缓冲，而旁边无注释的小重叠群只需 `8 mm` 紧凑间距时，命名向量就能做到精准按需分配。同样牢记按精确 `seq_id` 为多值 `gap` 命名，日后重排 `order` 时宽缓冲绝不会错移到别的接缝上。

## 在横排 `axis = "x"` 条带中准确理解各项间距方向 {#horizontal-spacing-note}

切换到 `axis = "x"` 后，全部间距术语会随布局干净旋转 `90°`：`column_gap` 变为上下两排之间的**竖直**走廊高度，而 `layout_sequences(gap = ...)` 与 `group_gap` 则变为各排内部相邻序列之间的**水平**间隔。由于横排标签大多上下停靠而不占左右空间，在宽屏幻灯片或双栏横幅上往往只需更紧凑的 `column_gap`（`24–34 mm`），就能同时保留舒展优雅的 S 形曲线。

## 叠加 `group_gap` 与 `column_gap` 时快速核对整体画幅高宽比 {#group-ratio}

只要在四序列桑基列里加入支系间隔（`group_gap = 22 mm`），**整列的物理总高度都会随之增高**。提前做个简单的心算检查——确保满足 `height >= sum(rail_heights) + sum(gaps) + top/bottom margins`——就能在第一次导出时便获得舒展平衡的杂志级版面。
