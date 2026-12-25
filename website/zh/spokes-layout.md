由于 `coord_spokes()` 与 `coord_collinear()` 共享完全同一套 `(along, across)` 轨带坐标框架，你可以直接把连续 GC% 曲线、偏差柱状条、离散色块带以及实时计算的 CDS 覆盖度挂在每根放射辐条旁——同时用 **`layout_sequences(group_by = seq_groups(...), group_gap = ...)`** 把亲缘相近的谱系归拢成独立的扇形支系。将支系分组与定量轨带结合，辐条图便能从单纯的共线性连线升级为信息丰满的多组学比较图。

## 给辐条按支系分组并挂载 GC% 面积轨带 {#groups-area}

旧版笔记里曾把 `group_gap` 错归到 `coord_spokes()` 名下。在现行 `ggchord` 接口中，**以度为单位的 `group_gap` 严格归属 `layout_sequences()`**，须与 `group_by = seq_groups(...)` 成对使用。下面将四条辐条划分为 **Group 1**（`A1`、`A2`）与 **Group 2**（`B1`、`B2`），在两支系之间额外拉开 `28°` 夹角，配合轻柔弯曲 `curvature = 0.12`，并在 `side = "positive"` 侧挂上 `GC%` 面积轨带：

{{example:spokes-geometry-tracks}}

逐层梳理这张支系多轨图的四个关键机制：

1. **支系夹角写在 `layout_sequences()` 中：** `group_by = seq_groups(by = "clade", order = c("Group 1", "Group 2"))` 配合 `group_gap = 28` 只在不同支系之间拉开额外扇区夹角，同支系内部成员保持紧凑邻接。请再次确认：`coord_spokes()` 仅支持 `inner_radius`、`curvature`（写在坐标系）与 `group_gap`（写在 `layout_sequences()`）；`layout_sequences()` 中仅允许径向参数，水平共线图专用的 `gap` 与 `segment_gap` 会被明确报错拒绝。
2. **每条轨带显式声明侧向、物理厚度与离轴间隙：** `layout_track("gc", side = "positive", thickness = 5.5, gap = 2.5)` 在每根辐条外侧预留一条距骨架 `2.5 mm`、宽 `5.5 mm` 的轨带走廊。因为两项都以毫米计，无论序列本身多长多短，轨带视觉粗细都保持完全一致。
3. **作用域 Y 轴将轨带刻度与主序列彻底隔离：** 把 `scale_y_continuous("GC%", limits = c(35, 70), breaks = c(40, 60))` 放进 `scale_for(..., tracks = "gc")`，确保 GC% 范围绝不会干扰任何其他轨带或主标尺。
4. **轨带图层建议加上 `inherit.aes = FALSE`：** 指定 `inherit.aes = FALSE` 可避免 `geom_track_area()` 意外继承主图 `ggchord()` 里与轨带表（含 `pos`、`gc_pct`）无关的默认映射。

## 在辐条两侧并排挂载偏差柱状轨带与分类色块轨带 {#bar-tile}

同一根辐条常常需要并排展现**两种性质截然不同的信号**——例如在 `"positive"` 侧挂载围绕 `baseline = 50` 上下波动的 **GC% 偏差柱状轨带**，同时在 `"negative"` 侧铺设紧凑的**基因组类别色块条带**（`Core`、`Island`、`Mobile`）：

{{example:spokes-track-bar-tile}}

检查保持双侧轨带干净无误的四处细节：

- **用 `"start"`、`"end"` 或 `"both"` 控制轴位置：** `layout_track(axis_position = ...)` 只接受 `"start"`、`"end"` 或 `"both"`，**不接受 `"none"`**。如需隐藏离散色块轨带（`class`）的 Y 轴数字刻度，应保留 `axis_position = "start"`，再在对应作用域标度里安静关闭：`scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "class")`。
- **用 `bounds = "clip"` 把色块裁齐在标尺两端：** 给 `geom_track_tile()` 加上 `bounds = "clip"`，可避免靠近 `pos = 1` 或 `pos = L` 的边界色块溢出辐条起止端点。
- **通过 `scale_for()` 彻底隔离两套填充配色：** 把 `GC > 50%` 的红蓝标度限定在 `tracks = "gc"`，把 `fill` 调色板 `Core`/`Island`/`Mobile` 限定在 `layers = NULL, tracks = "class"`，两份图例各自独立、互不覆盖。
- **双侧挂轨时略微扩大 `inner_radius`：** 负侧色块轨带会在轮毂附近占用 `gap + thickness`（`2 + 3.5 = 5.5 mm`）的径向空间，将 `inner_radius = 0.28` 提高到位 可让三条辐条的内侧轨带起点利落分开。

## 直接基于 GFF 注释实时计算真实 CDS 覆盖度轨带 {#real-tracks}

你完全不必提前在 `dplyr` 里手工分箱统计覆盖度——`ggchord` 轨带几何可以直接在原始区间特征表（`start`、`end`）上运行 `stat = "coverage"`。下面从 `genome_comparison_example` 取出三条完整噬菌体，把 **5 kb 窗口 CDS 覆盖度**与高一致性 BLAST 连带画在同一张星图里：

{{example:spokes-real-multitrack}}

这套写法非常精炼：直接把 `genes`（`seq_id`、`start`、`end`）交给 `geom_track_area(..., stat = "coverage", binwidth = 5000)`，`ggchord` 就会自动在各辐条上算出落在 `[0, 1]` 内的覆盖比例。顺便留意画面下方 **`OQ646790.1`** 的一处真实教学现象：因为 **`OQ646790.1`** 被翻设为 `orientation = -1`，统一的 `anchor = "end"` 标签随之落在了它指向圆心的内侧箭头端（`pos = 57,367` 旁，`57,367` 刻度处）——这也直观印证了为什么混排翻转辐条时，把翻转序列标签改设 `anchor = "start"` 或改为中段 `anchor = "center"` 会更齐整清爽！

## 辐条轨带几何与 `stat` 模式选型表 {#track-table}

| 轨带几何 | 所需数据列 | 常用 `stat` | 最适用的生物学信号 |
| --- | --- | --- | --- |
| `geom_track_area()` | `pos + y`（或 `start + end`） | `"identity"`、`"coverage"` | 平滑 GC% 偏移、基因密度、覆盖度曲线 |
| `geom_track_bar()` | `pos + y` | `"identity"`（配 `baseline`） | 围绕全基因组均值的正负偏差（`GC - 50%`） |
| `geom_track_col()` | `pos + y` | `"identity"` | 非负计数、测序深度、分箱评分 |
| `geom_track_tile()` | `pos + y` / 分类 `fill` | `"identity"`（配 `bounds = "clip"`） | 离散状态条带（`Core`、`Island`、`Mobile`、甲基化） |

## 支系分组与外挂轨带排查清单 {#tracks-troubleshoot}

- **把 `group_gap` 传给 `coord_spokes()` 报错：** 应把 `group_gap` 移入 `layout_sequences()` 并与 `group_by = seq_groups(...)` 并列书写（单位：度）。
- **给 `layout_track()` 传 `axis_position = "none"` 报错：** 改为 `axis_position = "start"`（或 `"end"`/`"both"`），再用 `scale_for(scale_y_continuous(..., guide = "none"), tracks = "<id>")` 隐藏刻度。
- **色块轨带超出 `pos = 1` 或 `pos = L` 边界：** 在 `geom_track_tile()` 中添加 `bounds = "clip"`。
- **双侧轨带在中心轮毂处挤撞：** 把 `inner_radius` 提高至 `0.28–0.34`，适度减小 `gap`，或通过第二个 `layout_track()` 把第二条轨带堆叠到 `"positive"` 侧。
- **覆盖度轨带一片空白或紧贴 `0`：** 确认 `geom_track_area()` 映射了区间列 `start` 与 `end`（而非单点 `pos`），并检查 `binwidth` 是否匹配基因组尺度（如 `50 kb` 噬菌体用 `5000`，而非 `50`）。

## 在不挤占扇区的前提下规划放射多轨带厚度预算 {#multitrack-budget}

往放射星图上挂定量轨带比往水平 `coord_collinear()` 上挂轨带更耗费空间，因为相邻辐条在靠近轮毂处会不断聚拢！给 `3–5` 条辐条叠加轨带时，请严格遵守**物理毫米预算**：

1. **保持单轨纤细克制（`thickness = 5–7 mm`、`gap = 2.0–3.0 mm`）：** 在 `160–200 mm` 宽的常规成图上，`6 mm` 厚的 GC% 面积轨或覆盖度条带既足够清晰，又不会侵占中心同源扇区。
2. **让定量轨带与主序列刻度分居两侧：** 把轨带挂在 `"positive"` 侧时，主刻度就放在 `"negative"` 侧（反之亦然），彻底杜绝 `60%` GC 刻度与 `40,000` 基因组坐标纠缠在一起。
3. **`>= 5` 辐星图每条辐条最多挂两条轨带：** 超过两条纤细轨带后，外端扇面会急剧膨胀而内侧夹角愈发局促。一旦确实需要纵向对齐 `4–6` 条平行组学轨带，请果断切换至 `coord_collinear()` 或 `coord_circular()`！

## 用 `seq_groups()` 让空白夹角传达系统发育层次 {#clade-story}

真实比较分析中，若把四条或六条基因组均等地摆在 `90°` 或 `60°` 上，视觉上会暗示它们亲缘距离处处相等。在 `layout_sequences()` 中传入 **`group_by = seq_groups(by = "clade", order = c("Group 1", "Group 2"))`** 并搭配 **`group_gap = 28`**（度），就能把扇区留白本身变成清晰的系统发育层次：同一支系成员紧凑靠拢，不同宿主支系或质粒不相容群之间则由醒目的宽阔夹角隔开。不过请保持 `group_gap` 克制在 `18°–36°` 之间——如果在四辐星图里盲目拉大到 `60°` 以上，组内邻居就会被压扁到不足 `30°`，连带与末端标签都会立刻挤作一团！

## 按基因组真实尺度合理选择 `stat = "coverage"` 的分箱宽度 {#coverage-bins}

将原始 GFF3 CDS 区间直接交给 `geom_track_area(..., stat = "coverage", binwidth = 5000)` 时，务必留意分箱宽度与序列长度的比例关系。在 `32–64 kb` 噬菌体上，`binwidth = 5000` 恰好切出 `7–13` 个干净分箱，既平滑又清晰地呈现出编码密集的结构模块与基因间调控低谷。但如果套到 `5 Mb` 细菌染色体上，`5000` 会产生 `1,000` 根密密麻麻的尖刺，印刷出来直接糊成一片实色！建议将 `binwidth` 设为**约占辐条总长的 `1/10` 至 `1/30`**，让每处波峰都清清楚楚。最后别忘了把覆盖度轨带的 Y 轴锁死在 `limits = c(0, 1)`（碱基覆盖比例），这样长度不一的多条辐条之间才能公平横向比较！

## 理解柱状轨带基线与双向偏差的生物学表达 {#bar-baseline}

在 `geom_track_bar()` 中设置 **`baseline = 50`**，就能把平淡的 GC% 数值向量瞬间转化成鲜明的偏差叙事：高于阈值的区段（例如水平转移获得的高 GC 基因组岛）从基线向外伸展，低于 `50%` 的富 AT 移动元件则向骨架内侧回落。如果省略 `baseline`，柱条默认从 `0`（或坐标轴下限）起跳，整条噬菌体在 `42%` 到 `62%` 之间的关键波动就会显得几乎一马平川！把 `fill = gc > 50` 与克制的蓝橙双色（`#4E8BA6` 对 `#B54F39`）配对使用，更同时用**方向与颜色双重通道**编码 GC 偏移，让读者一秒看清异质区段。

## 让多轨带小轴标题与主图例同样克制清爽 {#track-legends}

当同一根辐条同时挂上两条轨带（如 `spokes-track-bar-tile` 里的 `gc` 与 `class`、`"GC%"` 与 `"Class"`）时，请顺手审视每条轨带的小轴标题是否足够简短。因为 `axis_position = "start"` 会在每条辐条的 `pos = 1` 轮毂端都画出这条迷你轴，所以标题务必凝练（用 `"GC%"`、`"CDS cov"`，切忌写 `"Mean coding sequence coverage per 5 kb bin"` 之类冗长短句）；而对无需数字刻度的分类色块条带，只需 `scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "class")`，即可安静收起刻度线同时完整保留颜色图例！
