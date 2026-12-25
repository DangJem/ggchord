当你需要比较一组亲缘相近的质粒、病毒基因组或细胞器复制子时，把它们叠放在**同心圆环**上，就能让保守功能模块沿着清爽的环间走廊在径向上整齐对齐。在 `ggchord` 中，**`coord_circular(rings = "groups")`**（或 `"sequences"`）与 **`layout_ring()`** 协同控制每一环的半径、环间距、`start_angle` 与 `angular_gap`——并且严格校验**真实物理毫米净距**，绝不静默把环压成一团！

## 把序列分组分配到同心多环 {#allocate}

在 `coord_circular()` 中传入 `rings = "groups"`，即可让 `seq_groups()` 定义的每个分组各占一环（若想每条序列独享一环则传 `rings = "sequences"`）。下例把 **Outer**（`A1`、`A2`）与 **Inner**（`B1`、`B2`）分别安放在 `radius = 1.0` 与 `0.56`，并用 `scale_for(..., tracks = "signal", by = "ring")` 为每一环独立训练 Y 轴标度：

{{example:circular-multi-ring}}

感受一下 `by = "ring"` 如何保护动态范围：内环较高的数值（`10–28`）绝不会把外环较小的波动（`2–7`）压成一条贴地直线！

## 三环布局、相邻走廊与跨环路由策略 {#three-rings}

当连带在 **`route = "radial"`** 下横跨三个及以上同心圆环时，`ggchord` 会自动检查是否穿越了中间环：

- **`crossing = "auto"`（默认）：** 照常绘制流带，并打印简洁的跨环汇总警告。
- **`crossing = "error"`：** 只要有*任意*连接穿过中间环就立刻报错拦截——最适合严格保证整洁的相邻环演化比较图！
- **`crossing = "allow"`：** 静默绘制跨环流带不发警告。

把连接严格限定在相邻走廊（`Inner → Middle` 与 `Middle → Outer`）即可干净通过 `crossing = "error"`，并为中心的 `geom_seq_label_circle_center()` 留出宁静空间：

{{example:circular-three-rings}}

## 用 `angular_gap` 在 12 点钟开出对齐的标题缺口 {#header-gap}

真实的同心多环质粒演化图（如 `case-circular-rings.R`）需要一块整齐空间堆放三环名称（`pcDNA3.1(+)`、`pBluescript II`、`pUC19`），又不至于压住 DNA 闭环或流带。在 `layout_ring()` 中将 **`angular_gap`**（缺口角度）与 **`start_angle = -angular_gap / 2`** 成对书写，即可在每环 12 点钟位置精确居中开出对齐缺口：

{{example:circular-ring-gap-header}}

欣赏这幅双环比较里的几何巧思：**外环**取 `angular_gap = 18, start_angle = -9`，半径更小的**内环**则略加大至 `angular_gap = 26, start_angle = -13`，使两处缺口在 12 点钟呈现出几乎相等的*物理毫米宽度*！同时留意左侧那条**扭转的赤陶橙蝴蝶结连带**，直观标示倒位模块（`strand2 = "-"`），与右侧平滑的青绿正向同源带形成鲜明对比！

## `layout_ring()` 参数精确速查表 {#ring-table}

| 参数 | 所属函数 | 单位 / 选项 | 作用 |
| --- | --- | --- | --- |
| `rings` | `coord_circular()` | `"single"`、`"groups"`、`"sequences"` | 切换单环或多环分配模式 |
| `id` | `layout_ring()` | 精确组名或 `seq_id` | 指定要配置的同心环 |
| `radius` | `layout_ring()` | `(0, 1]` 内数值 | 相对半径（由外向内排列） |
| `gap` | `layout_ring()` | 物理 `mm` | 该环内侧的最小净距（最内环禁用！） |
| `start_angle` | `layout_ring()` | 自 12 点逆时针度数 | 独立旋转单环起点 |
| `angular_gap` | `layout_ring()` | 度数 | 在该环上打开对齐标题/接缝缺口 |
| `crossing` | `geom_link_ribbon()` | `"auto"`、`"error"`、`"allow"` | 中间环穿越处理策略 |

## 务必避开的多环排序头号大坑 {#ordering-gotcha}

**使用 `rings = "sequences"` 或 `"groups"` 时，务必显式传入 `layout_sequences(order = c("Outer", "Middle", "Inner"))`（或 `seq_groups(order = ...)`）！** 如果省略 `order`，`ggchord` 会按**字母序**排列环名——导致 `"Inner"` 被排到最外圈（`r = 1.0`）、`"Outer"` 反倒落在内圈，瞬间触发令人困惑的净距报错！显式声明由外向内的顺序能永久杜绝此坑。

## 多环净距与跨环报错排查 {#rings-troubleshoot}

- **报错 `Ring 'Inner' (r=1) and 'Outer' (r=1) cannot fit required radial clearance`：** 立刻补上 **`layout_sequences(order = c("Outer", "Inner"))`**，确保 `"Outer"` 真正位于外圈！
- **报错 `Innermost ring has no following gap`：** 删除最内环 `layout_ring()` 中的 `gap = ...`。
- **报错 `cannot fit required radial clearance of X mm`：** 放宽 `ggsave()` 画布（如 `width = 9, height = 9` 或 `12 × 12 in`）、适当调小内环 `radius`，或收窄外挂轨带的 `thickness`/`gap`。
- **意外收到穿越中间环的警告：** 调整环序使强同源对彼此相邻，或在确需展示远距跳跃时显式设为 `crossing = "allow"`。

## 清晰区分 `rings = "groups"` 与 `rings = "sequences"` {#groups-vs-seqs}

两种多环分配模式共享完全相同的 `layout_ring()` 机制，但对应两类不同的数据结构：

- **`rings = "sequences"`：** 为**每条完整分子分配唯一一环**（在对比 `2–4` 个单环质粒时最为简短直观，如 `circular-ring-scoped-tracks` 中的 `Outer`、`Middle`、`Inner`）。切记显式传入 `layout_sequences(order = c("Outer", "Middle", "Inner"))`，以免字母序把 `"Inner"` 排到 `"Outer"` 外圈！
- **`rings = "groups"`：** 把 `layout_sequences(group_by = seq_groups(by = ..., order = ...))` 定义的**每个分组映射到同一环上**——当你需要让**多条 scaffold、contig 或染色体片段**共用一环时必不可少（例如 `circular-multi-ring` 中 `A1` + `A2` 共居 `"Outer"`，`B1` + `B2` 共居 `"Inner"`）！

## 用简单弧长公式让各环 `angular_gap` 缺口等宽对齐 {#angular-math}

在多层同心圆上开对齐标题缺口时，记牢初中几何弧长公式：**`s = r × θ`**（物理缺口宽 = 半径 × 弧度）。外环（`r = 1.0`）上 `14°` 的物理宽足足是内环（`r = 0.5`）上 `14°` 的两倍！按半径反比略微放大内环 `angular_gap`（如 `outer = 18°`、`inner = 26–32°`）并统一搭配 `start_angle = -angular_gap / 2`，即可在 12 点钟切出上下视觉等宽、端庄对称的竖向标题槽——这正是 `circular-ring-gap-header` 与旗舰图 `case-circular-rings.R` 的秘诀！

## 负责任地使用 `crossing = "error"`、`"auto"` 与 `"allow"` {#crossing-discipline}

制作三环或四环发表图时，强烈建议默认先写 **`crossing = "error"`**！把流带严格约束在相邻走廊（`Inner ↔ Middle`、`Middle ↔ Outer`）内，能彻底避免杂乱弧线横切中间环骨架。只有当你需要诚实记录一次真实的**跨环跳跃同源事件**（例如某个祖先模块在中环质粒里丢失、却同时保留在内环与外环中）时，才切换为 `"auto"` 或 `"allow"`，并赋予醒目且低 `alpha` 的配色以区别于常规相邻环共线性！

## 实践中几层同心环最为舒展可读 {#ring-limit}

在常规 `10–12 in` 方形 PDF 上，**`2` 至 `4` 环**是公认的舒适黄金区——每条环间走廊保有 `18–30 mm` 径向空间，足够容纳蝴蝶结状倒位扭转与双面模块色条。一旦超过 `5` 环，最内圈周长会急剧萎缩难以读数，此时果断切换为 `coord_collinear()`（平行横行）或 `coord_chord()`（共享外圆）更为明智！

## 独立旋转各环 `start_angle` 让同源模块沿半径直列对齐 {#ring-align-rotation}

在真实质粒演化比较中，两份 GenBank 文件的 `1` 号碱基起点很少恰好重合——导致 `pUC19` 位于 3 点钟的 `AmpR` 模块在 `pcDNA3.1(+)` 上可能跑到 9 点钟去，迫使流带歪七扭八斜穿整个走廊！此时只需在各自的 `layout_ring()` 里独立调整 **`start_angle`**，就能把各环的 `ori`、`AmpR` 与 `lacZα` 精准旋转至**沿同一条半径上下对齐**，瞬间消除无谓扭曲，同时每环的刻度读数仍百分之百忠实于各自的原始 GenBank 记录！

## 理解 `layout_ring(gap = ...)` 的自动半径求解机制 {#gap-behaviour}

如果在内环省略显式 `radius` 而在外环指定 **`gap = 6`**（`mm`），`ggchord` 会根据导出画布尺寸自动求解满足 `inside_extent + gap + outside_extent` 的最大安全内环半径！牢记 `R/layout-ring.R` 的两条铁律：绝不要给最内环设置 `gap`（它下面再没有内环了），而且务必提前声明 `layout_sequences(order = ...)`（或 `seq_groups(order = ...)`），确保净距计算前“外环真居外、内环真居内”！

## 用 `facet_wrap()` 并排比较两条独立质粒谱系 {#ring-facets}

如果课题同时追踪**两条独立的工程载体演化谱系**（比如大肠杆菌克隆谱系对慢病毒表达谱系），只需在 `seqs` 或 `links` 上加 `lineage` 列，并借助 `facet_wrap(~lineage, ncol = 2)` 并排呈现两套同心多环图。保持一致的外环半径并导出充足宽度（如 `12 × 6.5 in`），就能在一张共享图例的大图里清爽对照两条演化路线！

## 理解 `layout_ring()` 中 `length_mode`、`align` 与 `anchor` 的对齐语义 {#ring-length-align}

除了 `radius`、`gap`、`start_angle` 与 `angular_gap` 之外，`layout_ring()` 还提供了 `length_mode`、`align` 与 `anchor` 三个参数，用来控制总长度不同的多条圆环如何分配视觉周长。保持默认的真实长度比例能够让读者一眼看出质粒大小差异；而显式指定对齐锚点——例如将保守的耐药盒或复制起点在每一环上都锁定到 `12` 点钟方向——则能让读者沿着径向直线由内向外直接比对插入与缺失，无需在脑海里来回旋转相邻圆环。

## 多环配置时为什么最内环不能设置 `gap` {#innermost-no-gap}

每条 `layout_ring(gap = ...)` 声明定义的都是当前圆环与*更靠内*相邻圆环之间的物理毫米走廊。由于最内环靠向圆心一侧已经没有邻居圆环，给它设置 `gap` 在几何上没有意义，也会触发明确的校验报错。务必先用 `layout_sequences(order = ...)` 按由外向内的顺序排好序列，在需要精确同心间距时显式指定 `radius`，并严格只给存在内侧邻居的外环与中环设置 `gap`。

## 使用 `rings = "groups"` 让多 contig 草案质粒保持同环紧凑 {#groups-multi-contig}

在把一条完整参考质粒与一个包含两条 contig 的组装草案做比较时，如果使用 `rings = "sequences"` 将三条序列各放一环，不仅会破坏视觉对称性，还会白白浪费一整圈同心空间。改把两条草案 contig 归入同一分组并使用 `rings = "groups"`，就可以让完整参考独占一环，两条草案 contig 则以细微角度断口共处另一环。这样既贴合“同一复制子的两个片段”这一生物学事实，也能让跨环同源连带保持简短清晰。

## 用克制的底色与中性骨架维持多环层次对比 {#ring-contrast}

同心圆环会成倍放大画面油墨密度：如果三环同时使用鲜艳粗骨架、高饱和基因箭头和不透明跨环连带，视觉上会彼此疯狂抢戏。更专业的设计是让结构骨架保持克制的浅灰蓝或深炭灰，把鲜明色彩严格留给正文正在讨论的关键基因家族或独特功能盒，并将背景同源连带压到低透明度（`0.18–0.32`）。这种视觉克制能让哪怕包含三条完整病毒基因组的多环图，依然保持教科书插图般的冷静与清晰。
