在闭合质粒圆环上，有两类结构情形比普通色条更考验作图功底：**跨越坐标原点（`L → 1`）的注释特征**，以及**在有限环内空间相互重叠的多类型元件**（启动子、RBS、复制起点与编码框）。灵活运用 **`segments` 列表列**、**`shape_spec()` 形状预设**与**优先级分道排布**，就能在严格忠实源坐标的前提下让每一枚元件清晰分明。

## 追踪跨越第 `1` 位碱基的分段注释 {#origin}

真实的 [pETDuet-1 图谱](plasmid-duet.md) 中包含一个 T7 启动子，它从 **`5,404–5,420 bp`** 出发并无缝跨越原点延续至 **`1–2 bp`**。切忌把这类特征简单写成 `start = 1, end = 5420`——那样会把短短 `19 bp` 的启动子错误铺满*整张* `5.4 kb` 质粒！正确做法是把两段升序区间放进同一行的 **`segments`** 列表列，让 `ggchord` 明白它们共同构成同一个在 12 点钟闭合接缝处首尾相接的生物学特征：

{{step:circular-split-origin:pieces}}

运行完整脚本并盯住 12 点钟位置，确认该启动子利落跨越 `5,420 → 1` 而绝未绕向反侧：

{{example:circular-split-origin}}

体会 `segments` 带来的三条科学保障：

1. **一行对应唯一生物学实体：** 两段区间共居一行，统计启动子总数或绑定单一 `geom_feature_label()` 时绝不会重复计数。
2. **每段坐标均保持严格升序（`start <= end`）：** `5404..5420` 与 `1..2` 忠实保留一基闭区间坐标——绝不使用负数或超过长度的 `5422` 伪坐标！
3. **接缝处无缝熔合：** 在 `coord_circular()` 的 12 点钟闭合接缝处，两段弧线平滑拼合成一条完整的 `19 bp` 短弧。

## 用 `shape_spec()` 定制环形特征轮廓 {#directions}

专业质粒图谱同时用**形状与颜色**区分功能类别，确保在黑白印刷版中也能一眼分辨 CDS、启动子、终止子与点状基序。下面在同一圆环上并排展示 **`"arrow_block"`**、**`shape_spec("arrow_flush", head_length = 2.6)`**、**`"block"`** 与单点 **`geom_site(shape = "diamond")`**：

{{example:circular-shape-presets}}

对照分子生物学经典制图习惯选用轮廓：

- **`shape = "arrow_block"`（青绿）：** 经典的带柄弯曲箭头，由弧形矩形主体和等比例三角箭尖组成——CDS、抗性基因与有向复制起点的绝对主力。
- **`shape_spec("arrow_flush", head_length = 2.6)`（赤陶橙）：** 利落的平尾箭头，并可精确锁定箭尖物理长度（`2.6 mm`），非常适合短小启动子或紧凑基因盒，避免过大的默认箭尖吞没主体。
- **`shape = "block"`（琥珀黄）：** 无方向弯曲色带，专用于无链区段、多克隆位点（MCS）或序列标签。
- **`geom_site(shape = "diamond")`（灰蓝）：** 精准锚定在单碱基位置（`pos = 890`）的点标记——注意 `geom_site(side = ...)` 仅接受 `"auto"`、`"positive"`、`"negative"` 或 `"both"`（不接受 `"inside"`）。

## 用优先级分道让长 CDS 稳居最外环 {#priority}

默认车道排布仅按起点排序，有时会把短短 `35 bp` 的 RBS 顶到最醒目的外道，却把长达 `520 bp` 的编码框挤到环心内侧。传入 **`position = position_lanes(side = "inside", order = "priority", priority = ~ end - start + 1, clearance = 2.0, lane_gap = 1.4)`**，即可确保**越长的特征越靠外紧贴 DNA 轨道**，越短的嵌套元件越整齐向内收缩——这正是 [pUC19 图谱](case-circular.md) 采用的经典技巧：

{{example:circular-priority-lanes}}

检查 `pPri` 内部整齐的同心层次：`long_CDS`（`521 bp`）稳坐紧贴双链轨道的第 1 道；`med_CDS`（`301 bp`）退入第 2 道；`short_prom`（`101 bp`）落入第 3 道；极短的 `rbs`（`36 bp`）乖巧收于最内侧——所有重叠位置在径向上依然严丝合缝对齐！

## 环形区间与分道控制参数速查表 {#interval-table}

| 控制参数 | 所属函数 | 关键选项 / 取值 | 用途 |
| --- | --- | --- | --- |
| `segments` | 特征 `data.frame` 列表列 | `data.frame(start, end)` 列表 | 将单个跨原点特征平滑包裹 `L → 1` |
| `shape` | `geom_feature()` / `geom_gene()` | `"arrow_block"`、`"arrow_flush"`、`"block"` | 区分有向与无向区间元件 |
| `shape_spec()` | 传给 `shape` | `head_length`（`mm`）、宽高比 | 精调箭尖物理尺寸 |
| `order = "priority"` | `position_lanes()` | 搭配 `priority = ~ end - start + 1` | 长 CDS 靠外、短调控元件向内收拢 |
| `clearance`, `lane_gap` | `position_lanes()` | 物理 `mm` | 控制离轴距离与同心车道间距 |

## 跨原点与分道排布常见问题排查 {#interval-troubleshoot}

- **一个短启动子莫名绕了质粒 `99%` 一整圈：** 检查它是否跨过 `L → 1` 却只写了 `start = 1, end = 5420` 而没配 `segments` 列表列！应把升序两段 `c(5404, 1)` 与 `c(5420, 2)` 放进 `segments`。
- **`geom_site()` 报错 `side must be one of auto, positive, negative, both`：** 请将 `"inside"`/`"outside"` 替换为 **`"negative"`** 或 **`"positive"`**。
- **短小 RBS 把长 CDS 挤进环内深处：** 将 `position_lanes()` 切换为 `order = "priority", priority = ~ end - start + 1`，让长度决定车道优先级。
- **两条相邻弧形箭头彼此擦碰：** 将 `lane_gap` 从 `1.4` 增大至 `2.0`（`mm`），或适当收窄 `geom_feature()` 的 `thickness`。
- **跨原点特征接缝处出现缺口：** 检查两段坐标是否在 `end = L` 与 `start = 1` 严密相接（一基闭区间，切勿写成 `0` 或 `L + 1`）。

## 在 `dplyr` 管线中安全构造 `segments` 列表列 {#segments-dplyr}

读入形如 `join(5404..5420,1..2)` 的真实 GenBank 跨原点记录时，请用 base R 或 `dplyr` 按以下三条安全规范构造 **`segments`** 列表列，切勿把两段错误拍扁：

- 父行仍保留 `start = 1`、`end = 5420` 仅作容器占位，但**务必**挂载 `segments = list(data.frame(start = c(5404, 1), end = c(5420, 2)))`，确保 `ggchord` 只绘出真实的 `17 bp + 2 bp = 19 bp` 两段弧，绝不画出虚假的 `5,420 bp` 满圈！
- 确保每段子区间都严格满足升序闭区间（`start <= end`，且严格位于 `1..L` 内）。
- 这一机制同样适用于**真核多外显子基因**（例如 `pcDNA3.1(+)` 中的内含子剪接表达盒），只需把各个外显子区间填入同一行的 `segments` 即可！

## 理解 `shape_spec()` 为何能让长短基因的箭尖同样匀称 {#shape-spec-scale}

在普通按比例缩放的箭头里，`100 bp` 短启动子的箭尖会细小得几乎看不见，而 `1,200 bp` 长基因的箭尖又笨重失调！**`shape_spec("arrow_flush", head_length = 2.6)`** 用**物理毫米（`mm`）**锁定箭尖长度，使得 `50 bp` 调控盒与 `1,500 bp` 编码框的箭尖视觉比例始终和谐统一！日常把 `head_length` 在 `1.6 mm`（高密度 `pUC19` 精细图）至 `3.0 mm`（教学演示大图）之间微调即可。

## 在 `position_lanes()` 中明智选择 `side = "inside"` 与 `"outside"` {#lane-sides}

经典克隆质粒图通常把所有 CDS、启动子和复制起点收在双链轨道**内侧**（`side = "inside"`），从而把环外周界完完整整让给水平折线标注、引物与单酶切位点。只有当**圆环内腔已经放了内部重复弧带（`3.6.6`）或厚实的内环 GC% 面积轨带（`3.6.7`）**时，才应把基因车道翻转到 `side = "outside"`，确保每一类信息各守一条干净的同心圆带！

## 当多个重叠基因等长时如何精调 `priority` 优先级 {#priority-ties}

若两条重叠基因长度恰好完全一致（比如都是 `300 bp`），`priority = ~ end - start + 1` 会按输入顺序稳定决出胜负。如果想强行规定**“永远把 `CDS` 排在最外第 1 道、把 `promoter`/`RBS` 压向内道”**，只需写一条极透明的组合表达式：**`priority = ~ ifelse(type == "CDS", 1e6, 0) + (end - start + 1)`**！这一行规则即可在承载 `50+` 元件的繁忙表达载体上守住清晰耐看的层级秩序。

## 在整篇论文的克隆载体间统一形状与配色语法 {#shape-conventions}

阅读分子克隆论文的同行通常期待一套高度一致的视觉符号语法。为项目固化如下的“形状 + 色彩”对照表，就能让所有载体图谱不言自明：

- **编码框与抗性筛选基因（`AmpR`、`KanR`、`GFP`、`Cas9`）：** `shape = "arrow_block"` 配沉稳区分色（抗性用赤陶 `#B54F39`、报告或目的基因用青绿 `#2A837C`）。
- **启动子与操纵序列（`T7`、`CMV`、`lacO`）：** 精巧的 `shape_spec("arrow_flush", head_length = 1.8)`，严格指向 `5' → 3'` 转录方向。
- **复制起点（`ori`、`f1 ori`、`ColE1`）：** 温暖琥珀黄（`#D59B17`）弧形箭头或色块，清晰区别于表达插入区。
- **无向标签、多克隆位点（MCS）与 poly(A) 信号：** 平直弯曲的 `shape = "block"`，绝不给无链注释元件强行加上方向箭头。
- **极短点状基序（`RBS`、切点标记、单碱基 SNP）：** 以 `geom_site(shape = "diamond")` 精准钉在真实坐标（`1..L`）上。

## 排查高密质粒上“神秘失踪”的微小特征 {#invisible-features}

如果新导入的一段 `12 bp` RBS 或 `20 bp` 操纵子在 `5,400 bp` 载体图上似乎看不见了，先算算它的圆心角（`12 / 5400 × 360° ≈ 0.8°`）——在普通屏幕分辨率下，`0.8°` 的窄缝几乎只有一根描边线那么细！切忌为了“看得见”去篡改夸大它的 `start`/`end` 坐标（那样会彻底毁掉科学诚实性！）；正确做法是把极短调控基序改画为锚定中点的 **`geom_site(shape = "diamond", size = 2.8)`**，或者改用物理定长箭尖的 `shape_spec("arrow_flush", head_length = 2.0)`，既清晰可辨又严守真实碱基跨度！

## 对比 `position_lanes()` 中 `collision = "shape"` 与跨度碰撞模式 {#collision-modes}

在 `position_lanes()` 中，`collision` 参数决定系统按哪一种几何轮廓判断两个特征是否发生碰撞并需要换道。默认值 `collision = "shape"` 会直接检测最终绘制出的实际轮廓——包括收尖的箭头头部与局部偏移——因此在箭头尖端与相邻特征之间仍有空隙时，不会贸然跳道浪费宝贵的径向空间。如果你在处理密集操纵子或调控盒时更希望保留保守的矩形净空带，可以把 `collision` 切为按整段 `[start, end]` 跨度判重。同时配合以毫米计量的 `padding` 与 `lane_gap`，就能确保高密度质粒在不同导出尺寸下都维持均匀利落的留白。

## 用 `max_lanes` 与 `order` 控制最大径向堆叠深度 {#max-lanes-order}

高度注释的克隆载体常常在短短 `1 kb` 的区段内同时叠着多种启动子变体、亲和标签以及嵌套 ORF。如果不设上限，`position_lanes()` 会持续向内或向外开辟新轨道，直到所有特征互不触碰，这很容易把内侧特征挤进圆环中心标题区。配合 `order = "priority"` 和清晰的 `priority` 表达式，可以把主干基因优先锁在最贴近骨架的主轨道上；同时用 `max_lanes` 作为探索绘图时的安全护栏，能够及早暴露失控的冗余注释，避免它们悄悄挤压质粒核心视觉区。

## 需要按正负链固定分道时改用 `position_lanes_strand()` {#lanes-strand}

在展示质粒或噬菌体转录极性时，如果所有 `+` 链基因都稳定位于骨架一侧、所有 `-` 链基因稳定位于另一侧，读者的理解负担会大幅下降。此时与其手工计算带正负号的偏移量，不如直接调用 `position_lanes_strand()`。它提供的 `neutral` 与 `bidirectional` 参数可以明确规定无链向标记（例如复制起点或筛选注释）应当停靠在哪一侧，即使后续对特征表做了子集筛选，正负链的空间语义依然稳定可预测。
