两两序列比对天然具有**方向性**：每一条命中都从**查询端**（`seq_id`、`start`、`end`）指向**目标端**（`seq_id2`、`start2`、`end2`）。不同于 `coord_collinear()`（每条参考只在单列竖排中出现一次）或 `coord_chord()`（每条参考只在圆环上出现一次），**`coord_sankey()` 会把全部登记序列镜像陈列在两排平行列上**：默认左侧为**查询列**（query bank），右侧为**目标列**（subject bank）。所有比对流带统一自左向右横跨中央走廊，让有向流动、自身重复与非对称查询/目标角色一目了然。

## 在镜像双列上读懂有向区间宽度 {#draw}

从两条简短的教学序列——**A**（`100 bp`）与 **B**（`80 bp`）——开始，它们自动镜像出现在走廊两侧。两条有向命中从左侧查询列的 **A** 流向右侧目标列的 **B**：一段 `21 bp` 的匹配（`A 20–40` → `B 30–50`）与一段 `6 bp` 的匹配（`A 70–75` → `B 10–15`）。

{{example:first-sankey}}

先从这幅极简镜像图直接读出四条核心几何事实：

1. **每条序列自动呈现两份副本：** **A** 与 **B** 同时排布在左侧查询列与右侧目标列上。即使某份副本既无出发连接也无抵达连接，它依然会稳稳显示在列中，避免读者把“无匹配”误判为“被筛除”。
2. **流动方向严格取决于 `seq_id` → `seq_id2`：** `coord_sankey()` 绝不会自动凭空捏造反向连接。如果想画一条从 **B**（查询）返回 **A**（目标）的命中，必须在输入表里显式写入 `seq_id = "B"`、`seq_id2 = "A"` 的记录。
3. **带宽忠实反映两端真实碱基跨度：** 在默认 `length_mode = "proportional"` 下，两列均保持线性均匀的 `1..L` 标尺，因此 `A 20–40` 的端面明显比 `A 70–75` 更宽，读者可以直接在接触面检验长度差异或局部扩张缺失。
4. **规范实例 ID 在所有朝向下保持统一：** `ggchord` 在底层统一为查询端副本赋予 **`"left:<seq_id>"`**，为目标端副本赋予 **`"right:<seq_id>"`**——哪怕后续通过 `axis = "x"` 把双列旋转为上下横排（详见 `3.5.2` 与 `3.5.7`），这两个前缀依然不变。

## 在中央走廊中清爽绘制基因组内部自身连接 {#self-links}

把序列镜像到两侧还有一大独门优势：**无痛展示自身重复与旁系同源**。在水平 `coord_collinear()` 里，把 **A** 连回 **A** 必须在行外绕出一个别扭的大弯；而在 `coord_sankey()` 中，**`sankey_self_links = TRUE`** 原生开启——凡是 `seq_id == seq_id2` 的命中，都能水平穿过中央走廊从 `"left:A"` 直达 `"right:A"`，与跨基因组连接（`A → B`）并排共存、互不干扰：

{{example:sankey-self-links}}

仔细辨认图中三条不同配色的流带：青绿色（`Self (A -> A)`）在上方水平串联 `A 15–35` 与 `A 45–65`；紫色（`Self (B -> B)`）在下方水平串联 `B 25–48` 与 `B 50–72`；琥珀黄色（`Cross (A -> B)`）则斜向跨越两列。加上 `tip = "to", tip_length = 2.8` 为每条流带末端补上清晰的箭头尖端，让读者绝不会混淆上游拷贝（`A 15–35`）与下游旁系拷贝（`A 45–65`）。

## 扩展至三条真实噬菌体基因组 {#intermediate}

接下来过渡到随包数据 `genome_comparison_example` 的三条完整病毒基因组：**MT108731.1**（`64,323 bp`）、**MT118296.1**（`32,090 bp`）和 **OQ646790.1**（`57,367 bp`）。将 CDS 过滤至 `>= 1,200 bp`、BLAST 匹配过滤至 `>= 85%` 一致性后，核心同源流带在中央走廊内一目了然：

{{example:sankey-intermediate}}

观察这幅真实对比图中协同工作的四个优良习惯：

- **沿特征平滑避让：** `geom_link_ribbon(..., avoid = "smooth")` 在 `MT108731.1` 沿线遇上红色 CDS 箭头时自动雕出一道平滑白色避让凹槽，使黄色高一致性流带与编码基因同时清晰可辨。
- **经 `scale_for()` 隔离两套填充标度：** 分别为连带层与基因层赋予 `id = "hits"` 和 `id = "genes"`，连续 `scale_fill_identity_pct()` 与离散 `scale_fill_strand()` 就能安全并排共存、零冲突。
- **显式设定走廊宽度（`column_gap = 60`）：** 在 `coord_sankey()` 中以物理**毫米（`mm`）**指定 `column_gap`，给 `64 kb` 流向 `32 kb` 的宽幅弧带留足横向舒展空间，避免弯折过急。
- **起点锚定避免撞线：** 使用 `geom_seq_label(anchor = "start", label_layout = label_layout_fixed(offset_along = -4))` 把序列登录号干净地推离竖直骨架与刻度线。

## 参数归属对照：`coord_sankey()` 与 `layout_sequences()` {#ownership}

桑基双列图的每个布局参数都有唯一明确的归属函数（直接核对自 `R/coord-sankey.R` 与 `R/layout-sequence.R`）：

| 参数 | 所属函数 | 单位 / 取值范围 | 作用说明 |
| --- | --- | --- | --- |
| `axis` | `coord_sankey()` | `"y"`（默认，左右）/ `"x"`（上下） | 切换竖向双列与横向双排布局 |
| `column_gap` | `coord_sankey()` | 单个正数标量（`mm`） | 控制查询列与目标列之间的走廊净宽 |
| `curvature` | `coord_sankey()` | 有符号数值标量 | 轻柔统一弯曲镜像双列骨架 |
| `fit`, `clip` | `coord_sankey()` | `"geometry"` / `"labels"`、`"on"` / `"off"` | 对称分配双侧外延标签画布留白 |
| `gap` | `layout_sequences()` | 标量或逐序列（`mm`） | 控制每列内部相邻序列之间的纵向间距 |
| `group_by`, `group_gap` | `layout_sequences()` | `seq_groups(...)` / `mm` | 在不同系统发育支系之间插入额外留白 |
| `order`, `orientation` | `layout_sequences()` | `seq_id` 向量 / 命名 `1` 或 `-1` | 重排序列顺序并翻转方向（保留 `1..L` 刻度） |
| `length_mode` | `layout_sequences()` | `"proportional"` / `"equal"` | 真实碱基比例缩放 vs. 等长展示 |
| `windows` | `layout_sequences()` | `instance_id`、`seq_id`、`start`、`end` | 裁剪长基因组窗口并保留真实刻度 |

同时牢记 `ggchord` 强制拦截的两条边界：**`coord_sankey()` 不支持 `segment_gap`**（同行多段碎片属于 `coord_collinear()`），且在 `coord_sankey()` 上**不支持 `route = "shared"`**（仅支持 `route = "curve"` 与 `route = "straight"`）。

## 在 `coord_sankey()`、`coord_collinear()`、`coord_chord()` 与 `coord_spokes()` 间抉择 {#comparison}

四个视图共享完全相同的规范 `ggchord` S3 数据表，请直接依据你想论证的科学问题选用投影：

| 生物学论证重点 | 推荐视图 | 为何选用 `coord_sankey()`（或改选他图） |
| --- | --- | --- |
| 有向 `query → subject` 流向、自身重复、非对称双端角色 | `coord_sankey()` | 清晰拆开查询出发列与目标抵达列 |
| `3–8` 条对齐单倍型的严格局部基因顺序 | `coord_collinear()` | 无需重复画两份骨架，纵向对齐最直观 |
| `5–12` 条基因组的高密度全对全同源网络 | `coord_chord()` | 共享圆内空间避免过陡的对角斜带 |
| 一条焦点基因组对比 `2–5` 条伙伴并保持直尺刻度 | `coord_spokes()` | 宽阔扇形夹角围绕轮毂均匀分隔各序列对 |

## 准确阅读任意桑基双列图的四步法 {#reading-guide}

拿到一张多基因组桑基图时，建议按以下四步依次核查，避免仅凭亮色宽带误读匹配归属：

1. **先认双排角色：** 确认哪一侧是查询端（`"left:<seq_id>"`，左列或上排）、哪一侧是目标端（`"right:<seq_id>"`，右列或下排）。
2. **沿走廊完整追踪起止刻度：** 核对流带离开查询端时的真实刻度（`start..end`）与抵达目标端时的刻度（`start2..end2`）；两侧同色骨架代表同一分子的两份展示副本。
3. **区分自身重复与跨基因组同源：** 连接同色骨架的水平流带（`A → A`）表示旁系同源、串联重复或内部保守区段；斜跨不同颜色骨架（`A → B`）则表示跨基因组匹配。
4. **逐条检查骨架箭头朝向：** 确认是否存在 `orientation = -1` 翻转展示的序列，并核验正反两种朝向下刻度均忠实显示原始 `1..L` 坐标。

## 为何有向 `query → subject` 语义能杜绝误读 {#directed-semantics}

在 BLAST 或 MUMmer 等比较基因组学流程中，每一行输出天然带着不对称配对：第一端来自**查询（query）**文件，第二端来自**目标（subject）**文件。`coord_chord()` 与 `coord_collinear()` 等单副本视图只把每条基因组画一次，一旦方向本身承载科学含义（例如区分“新分离株 A 比对至参考株 B”与“参考株 B 比对至分离株 A”），读者就不得不反复查图注或辨认细小箭头。`coord_sankey()` 从结构上彻底消除了这种歧义：**左列（或上排）永远代表查询端，右列（或下排）永远代表目标端。** 即便输入表同时含有 `A → B` 与反向 `B → A` 两条命中，两者也能自左向右透明穿行在中央走廊中，彼此绝不覆盖坍缩。

## 初次绘制桑基双列图时最常遇到的四个误区 {#first-mistakes}

- **期待 `A → B` 自动生成反向的 `B → A`：** `ggchord` 绝不会静默复制比对记录。如需同时展示双向最佳命中，必须在输入表中显式保留两个方向的行。
- **把 `gap` 与 `column_gap` 弄混：** 记住 `layout_sequences(gap = ...)` 控制的是*同一列内部相邻序列之间的间隔*，而 `coord_sankey(column_gap = ...)` 控制的才是*镜像双列之间的中央走廊宽度*。
- **遇到长登录号时漏掉 `fit = "labels"`：** 像 `MT108731.1` 这样的真实登录号会向左右两翼外伸；务必以 `coord_sankey(..., fit = "labels", clip = "off")` 收尾，防止文字在导出 PDF 时被边缘削平。
- **从弦图脚本照搬 `route = "shared"`：** `coord_sankey()` 只支持 `route = "curve"` 与 `route = "straight"`；请将 `"shared"` 替换为 `"curve"`（并在有基因箭头时配合 `avoid = "smooth"`）。

## 从教学小表迈向真实噬菌体项目的四项习惯 {#first-checklist}

在把 `first-sankey` 推广到真实论文图之前，提前养成四个好习惯：始终依据 FASTA 文件头填写完整分子长度构建 `seqs`，不要用最大比对坐标反推长度；从 `read_blast()` 原样保留 `strand` 与 `strand2` 列，确保倒位证据随时可追溯；只要同一张图里存在两个依赖 `fill` 的图层，立刻分别赋予显式 `id`（`"hits"`、`"genes"`）；并在最终投稿的目标栏宽下调用 `measure_ggchord_layout()` 核验，确保 `column_gap`、`gap` 与字号比例严格契合印刷成品。
