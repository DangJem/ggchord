镜像双列布局（`coord_sankey()`）中的每一条序列都拥有**两个独立的展示槽位**：一个在查询列，一个在目标列。如果不加显式实例限定，你添加的每一枚基因箭头、SNP 菱形或序列名都会自动同时出现在**两列**上，瞬间让墨迹翻倍并挤满中央走廊。只要映射带有规范前缀 **`"left:<seq_id>"`** 与 **`"right:<seq_id>"`** 的 **`instance_id`**，无论竖向（`axis = "y"`）还是横向（`axis = "x"`）视图，都能实现外科手术般精准的按侧标注。

## 用 `"left:"` 与 `"right:"` 把标注定向放到指定一侧 {#instances}

下例中，分链基因箭头**只画在左侧查询列**（`"left:A"`、`"left:B"`），而干净的序列名**只画在右侧目标列**（`"right:A"`、`"right:B"`）：

{{example:sankey-instance-filter}}

从这幅极简示例牢记三条核心规则：

1. **始终显式构造 `"left:<seq_id>"` 与 `"right:<seq_id>"`：** 不要仅凭行号猜测归属。在 `aes()` 中显式绑定 `instance_id`，才能精准把 `geom_gene()` 限制在左列、把 `geom_seq_label()` 限制在右列。
2. **切换 `axis = "x"` 后前缀保持完全不变：** 即便将桑基图旋转成上下横排，`"left:"` 依然指代查询排（上方），`"right:"` 依然指代目标排（下方）。
3. **展示副本绝不虚增生物学计数：** 在画面上将 **A** 与 **B** 画出两份不会复制源特征或比对行数——`instance_id` 仅仅声明某条记录*显示在哪一列*。

## 让镜像双列的基因箭头分别朝外排开 {#both-banks}

有些时候你确实希望在**双列两侧**都看到 CDS 注释——例如四基因组旗舰案例（`case-sankey.R`），读者需要在流带离开与抵达两端同时对照基因身份。保持中央走廊清爽的秘诀是**按列镜像翻转偏移正负号**：左列基因向外左移（`position_offset(-2.6)`），右列基因向外右移（`position_offset(2.6)`）：

{{example:sankey-both-banks-genes}}

同时留意 **`scale_for(scale_fill_strand(name = "Strand"), layers = c("left_g", "right_g"))`** 如何把 `id = "left_g"` 与 `id = "right_g"` 绑定到同一份图例，通过 `scale_for()` 不波及 `hits` 或轨带，它们就能共享唯一一份 `Strand` 图例而毫无冲突，同时又不影响连带层或外挂轨带！

## 为查询端与目标端分配非对称的科学标注角色 {#asymmetric}

当**查询序列与目标序列承担不同证据角色**时，镜像双列最能发挥威力——例如在左侧查询株（`"left:A"`）标出新检出的候选 SNP 位点，同时在右侧参考基因组（`"right:B"`）标出已注释的编码基因：

{{example:sankey-asymmetric-roles}}

各层如何用最少墨迹讲清完整证据链：

- **仅画在查询端的 SNP（`q_sites`）：** `instance_id = "left:A"` 将三枚菱形牢牢锁在左列外翼（`side = "negative"`），直观突出流出区间（`A 20–52`）内的多态位点。
- **仅画在目标端的 CDS（`s_genes`）：** `instance_id = "right:B"` 让正链基因箭头单独停靠右列（`position_offset(2.8)`），一眼揭示是哪个目标编码框承接了流入比对（`B 15–47`）。
- **明确方向尖端（`tip = "to"`）：** 箭头尖端清楚交代查询变异映射*至*目标基因，而非反向解释。

## 桑基图实例定向方案速查表 {#instance-table}

| 场景 | 推荐 `instance_id` 配置 | 竖排 `axis = "y"` 侧翼建议 |
| --- | --- | --- |
| 左列看基因，右列仅看序列名 | 基因用 `left:<seq_id>`，标签用 `right:<seq_id>` | 基因左移（`offset < 0`），序列名置右 |
| 双列对称展示 CDS | 拆分 `left_g`（`left:`）与 `right_g`（`right:`） | 双侧朝外，经 `scale_for(..., layers = c("left_g", "right_g"))` 共享图例 |
| 非对称查询 vs. 目标证据 | `geom_site` 放 `left:`，`geom_gene` 放 `right:` | 让外翼彻底免受无关信息干扰 |
| 双翼完整旗舰标签 | 复制 `genes` 分别填 `left:`/`right:` + `geom_gene_label()` | 左列 `side = "negative", hjust = 1`；右列 `side = "positive", hjust = 0` |

## 厘清 `layer_id`、`feature_id` 与 `instance_id` 三重身份 {#three-ids}

在复杂多列桑基图中，`ggchord` 借助三层正交标识符彻底杜绝静默错位：

1. **`layer_id`（`id = "left_g"`、`id = "right_g"`）：** 标识**绘图图层**，让 `scale_for()` 与 `geom_gene_label(layer = ...)` 精准锁定目标几何层。
2. **`feature_id`（写在 `aes()` 内）：** 标识**生物学记录**（如 `paste(seq_id, start, end, strand, sep = "/")`），无论怎样筛选排序都能把标签贴回正确箭头。
3. **`instance_id`（写在 `aes()` 内）：** 标识**展示副本**（`"left:A"` 对 `"right:A"`），使同一条真实基因能在左右两翼各自拥有独立的标签位置！

## 重复、消失与错位按侧标注排查 {#instances-troubleshoot}

- **标注意外同时出现在两侧：** 检查 `instance_id` 是否已写入 `aes()` 并包含精确的 `"left:<seq_id>"` 或 `"right:<seq_id>"` 字符串。
- **切换到 `axis = "x"` 后按侧标注全部消失：** 把误猜的 `"top:"`/`"bottom:"` 改回规范前缀 **`"left:"`**（上排查询）与 **`"right:"`**（下排目标）。
- **绘制 `left_g` 与 `right_g` 后出现重复 `Strand` 图例：** 将两个图层 ID 合进同一个 `scale_for(scale_fill_strand(...), layers = c("left_g", "right_g"))` 调用即可共享单份图例。
- **左右文字挤撞进中央流带走廊：** 核对竖向 `axis = "y"` 下的外侧方向：左列外推应为 **`side = "negative"`（`hjust = 1`）**，右列外推应为 **`side = "positive"`（`hjust = 0`）**。

## 在真实 R 管线中优雅维护 `left:` / `right:` 按侧子表 {#instance-pipelines}

不要在电子表格里手动复制两份注释表，也不要在脚本里到处硬编码一长串字符串向量——直接像旗舰案例 `case-sankey.R` 那样，用一个简洁的 `lapply(c("left", "right"), ...)` 搭配 `dplyr::mutate(instance_id = paste(column, seq_id, sep = ":"))` 动态生成按侧表。这种写法从 `2` 条教学序列平滑扩展到 `8` 条真实基因组都毫不费力，彻底杜绝拼错 `"left:<seq_id>"` 前缀，还能顺手通过 `if (column == "left")` 自动成对切换 `side` 与 `hjust`。

## 混用“未限定实例图层”与“按侧限定图层”的运作规则 {#mixed-instance-layers}

有一条非常实用的细节常被新手忽视：**在 `geom_seq_arrow()` 或 `geom_gene()` 中省略 `instance_id` 会自动在*镜像双列两侧*同步渲染**，而**一旦映射 `instance_id` 则严格限定只渲染点名的那一侧**。在同一张图里混用这两种写法不仅完全合法，而且是最地道的习惯：让 `geom_seq_arrow()` 全局绘制以保持双列完整骨架，再把 `geom_site()` 限定到 `"left:<seq_id>"`、把 `geom_gene_label()` 拆分到朝外展开的 `"left:"` / `"right:"` 图层！若同时为 `left_g` 与 `right_g` 挂载 `scale_for()`，只需写成 `layers = c("left_g", "right_g")` 就能优雅共享唯一一份图例。

## 发表前核验镜像实例覆盖度的两步快检 {#instance-audit}

导出正式论文的多列桑基图之前，顺手做两项极快检查：逐表查看 `unique(df$instance_id)`，确认每个 `left:` / `right:` 后面的序列名与 `seqs$seq_id` 一字不差（尤其别漏掉 `.1` 这类版本后缀！）；再配合 `3.5.11` 的 `measure_ggchord_layout()` 与 `map_ggchord_position()` 验证每个关键生物学位点在目标 PDF 画布上都精准落在预期一侧。

## 最适合采用非对称镜像双翼的四类科研场景 {#asymmetric-use-cases}

除了常规的噬菌体两两对比，非对称按侧标注的 `coord_sankey()` 桑基双列图在许多方向性生物学问题里格外惊艳：**把 CRISPR 间隔序列（`left:`）映射到入侵噬菌体的原间隔靶点（`right:`）**、**把引物结合位点（`left:`）连到扩增模板（`right:`）**、**展示接合质粒转移起点（`left:`）如何落入受体染色体（`right:`）**，以及**把 GWAS 标签 SNP（`left:`）精准关联到下游候选基因（`right:`）**。将查询端证据留在左翼、目标端背景留在右翼，无需多余文字就能把实验与因果方向交代得清清楚楚！

## 拆分 `left_g` 与 `right_g` 后避免两个常见 `scale_for()` 疏漏 {#split-scale-pitfalls}

当你把编码基因拆分成左右两个独立图层——`geom_gene(id = "left_g", data = left_genes)` 与 `geom_gene(id = "right_g", data = right_genes)`——时，请留意两条极易忽略的规则：

1. **只有映射语义一致的两层才适合共享同一份图例：** 使用 `scale_for(scale_fill_strand(name = "Strand"), layers = c("left_g", "right_g"))` 可把两层的离散调色板合并成唯一清爽的 `Strand` 图例；但若左列映射 `fill` 为 `strand` 而右列映射基因 `type`，则必须拆成两条*各自独立*的 `scale_for()`，避免图例语义混淆！
2. **切勿在 `layers = ...` 中遗留失效的旧图层名：** 日后如果把 `id = "left_g"` 改名为 `"query_genes"`，请同步更新 `scale_for()` 与所有 `geom_gene_label(layer = ...)` 引用，否则 `ggchord` 会因失效 `id` 主动报错拦截。

## 不用粗大横幅也能让镜像双列角色不言自明 {#subtle-bank-cues}

在版面顶部紧凑的期刊投稿图里，大可不必在图题上方强行塞进硕大的 `"QUERY"` 与 `"SUBJECT"` 粗体横幅——只要善用**指向目标的 `tip = "to"` 箭尖流带**、**左列外翼变异位点（`geom_site()`）**与**右列参考基因箭头（`geom_gene()`）**，再配合图注里简洁的一句话（`"Left: query isolates; right: reference genomes."`），就能以极克制的学术审美把镜像角色交代得一清二楚。

在把含镜像定向的脚本交给协作者复现时，建议顺手在 `instance_id = paste(column, seq_id, sep = ":")` 旁留一行简短注释，明确说明无论是 `axis = "y"` 还是 `axis = "x"`，`"left:"` 始终对应查询列而 `"right:"` 始终对应目标列，彻底避免他人误改。

坚持这一统一命名习惯，能够让不同项目之间的桑基图脚本一目了然、随时互相复用，也避免在为期刊版面旋转方向时不小心把按侧注释画反。
