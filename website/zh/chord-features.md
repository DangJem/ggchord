当连带清楚揭示出“哪些序列彼此同源”之后，紧接着的生物学问题是：*这些区段里到底分布着哪些元件*——编码基因、操纵子、调控模块、可移动元件还是点突变位点？在 `ggchord` 中，每类注释都拥有独立图层——`geom_gene()`、`geom_feature()`、`geom_primer()`、`geom_seq_region()` 与 `geom_site()`——可以直接向同一张弦图自由叠加多张注释表，既无需合并数据框，同类层之间也绝不互相覆盖。

真实基因组经常在同一区段重叠排布正负链基因。本节系统讲解物理毫米级分道策略（`position_lanes_strand()`、`position_lanes()`、`position_lanes_group()` 与 `position_spread()`）、用 `shape_spec()` 定制分部着色的复合轮廓，并通过三条真实噬菌体基因组的综合弦图完成从教学玩具到科研实战的平稳过渡。

## 将重叠的正负链基因分离到不同轨道 {#lanes}

每条区间特征只需提供 `seq_id`、升序闭区间（`start <= end`）以及真实生物链向 `strand`（`"+"`、`"-"` 或 `"."`）。下例中，序列 **A** 上 `60–75 bp` 的正链基因与 `65–80 bp` 的负链基因在 `65–75` 处重叠。

加上 `position = position_lanes_strand()` 后，正链箭头排入 `"positive"`（外侧）轨道，负链箭头排入 `"negative"`（内侧）轨道，所有偏移都按物理毫米求解，而两端坐标依然沿径向严格对齐各自刻度：

{{example:chord-gene-lanes}}

留意 `position_lanes_strand()` 并没有沿弧左右移动任何一个基因。正因分道净距以毫米计算（默认 `clearance = 1`、`lane_gap = 1`），即使更换画布尺寸，重叠基因依然保持清爽分离，省去手工试探数值偏移的繁琐步骤。

## 对比自动紧密分道与按分类分组分道 {#lane-strategies}

当多个特征在骨架**同一侧**发生重叠时，请根据你想讲述的生物学重点选择分道策略：

- **`position_lanes(side = "negative")`**：以最少的轨道数自动打包重叠区间，紧贴骨架排布（支持 `order = "source"` 或 `"priority"` 配合 `priority` 表达式，让长基因稳居贴近骨架的第一道）。
- **`position_lanes_group(by = "grp", side = "negative")`**：按分类列（本例中的 `"Core"` 与 `"Mobile"`）划分连续的轨道区块，即使坐标不重叠，同类功能元件也会整齐聚拢在同一视觉带上。
- 同族其他专用助手也遵循完全一致的接口：`position_lanes_manual(lane = ...)` 遵守显式整数轨道号、`position_lanes_transcript(unit = ...)` 让同一转录本的所有外显子对齐在一行、`position_lanes_frame(frame = ...)` 排布六个阅读框、`position_follow(layer = ...)` 让结构域高亮自动贴附到指定特征层。

在完全相同的六条重叠区间上并排对照自动打包（**左**）与分组分道（**右**）：

{{example:chord-lane-strategies}}

可以看到，`position_lanes_group()` 把六支箭头梳理成两条一眼可读的色带：读者无需在混杂轨道间来回对照颜色，就能立刻扫清所有 `"Core"` 核心基因与 `"Mobile"` 可移动元件。

## 高亮背景区段并散开拥挤的点位 {#regions-sites}

并非所有生物学注释都要画成方向箭头。使用 **`geom_seq_region()`** 可以在大段目标区域（如毒力岛或前噬菌体插入区）后铺开半透明背景带；使用 **`geom_site()`** 则可以精确标出单个残基位置（`pos`），如 SNP、催化位点或调控基序。

当多个点位紧密挤在几个碱基之内（下例中的 `30, 32, 34, 36 bp`）时，直接画在骨架上势必重叠。加上 **`position_spread(side = "positive", max_displacement = 16, padding = 0.8)`** 后，四个 SNP 菱形会沿着清晰的短引线向外散开，而源记录中的 `pos` 丝毫不变：

{{example:chord-regions-sites}}

留意 `52 bp` 处孤立的 `Motif` 菱形依然安静贴近骨架，只有拥挤处的四个 SNP 平滑散开。如果密集程度超出 `max_displacement` 容许范围，`ggchord` 会明确报告拥挤冲突，绝不静默丢弃任何一个观测点。

## 用 `shape_spec()` 定制分部着色的复合轮廓 {#custom-shapes}

内建预设（如 `"arrow_flush"`、`"arrow"`、`"block"`、`"diamond"`、`"tick"`）足以应付绝大多数注释。如果希望定制箭头头部比例或让箭身与箭头使用不同颜色——并且依然让轮廓**沿圆弧自然贴合弯曲**——只需用 **`shape_spec()`** 定义可复用的形状规范：

{{example:chord-custom-shapes}}

上例中的 `shape_spec(name = "arrow_flush", head_length = 3.2, body_fill = "#2A837C", head_fill = "#D59B17")` 将所有特征统一渲染为青绿色箭身配 `3.2 mm` 金色箭头。由于 `head_length` 使用物理毫米单位，即使把短小的调控元件与较长的编码区排在同一圈上，箭头依然保持干脆一致的比例。

## 特征图层家族与分道策略速查 {#feature-reference}

`ggchord` 中的每类注释几何都接收同一套规范坐标（`seq_id`、`start`、`end`、可选 `strand`，点位则用 `pos`），并共享物理毫米级分道体系。按生物学含义选择最贴切的图层，能让代码意图与默认视觉预设同时保持清晰：

| 图层函数 | 规范位置角色 | 默认视觉形态 | 典型生物学对象 |
| --- | --- | --- | --- |
| `geom_gene()` | `start`、`end`、`strand` | 齐平方向箭头（`shape = "arrow_flush"`） | CDS、tRNA、操纵子、ORF |
| `geom_feature()` | `start`、`end`、可选 `strand` | 通用区间标记（`block`、`arrow` 或自定义 `shape_spec`） | 启动子、重复序列、蛋白结构域、基因盒 |
| `geom_primer()` | `start`、`end`、`strand` | 纤细方向引物箭头 | PCR 引物、测序寡核苷酸、探针结合位 |
| `geom_seq_region()` | `start`、`end` | 半透明背景高亮带 | 毒力岛、前噬菌体插入区、GC 异常区块 |
| `geom_site()` | `pos`（单碱基/单残基） | 点标记（`diamond`、`tick`、`circle`） | SNP、酶切位点、催化活性残基 |

### 分道策略选型指南

- **正负链基因共存**：首选 **`position_lanes_strand()`**，瞬间把正链（`"+"`，外侧）与负链（`"-"`，内侧）分离到骨架两侧，读图效率最高。
- **单侧紧凑打包**：使用 **`position_lanes(side = ...)`**，以最少轨道数消除重叠；若希望长基因稳居贴近骨架的第一道，传入 `order = "priority"` 与 `priority` 表达式（例如 `end - start`）。
- **按功能分类聚拢**：使用 **`position_lanes_group(by = ...)`**，宁可多占一条空道，也要把同类功能元件（如 `"Core"` 与 `"Mobile"`、`"Structural"` 与 `"Replication"`）整齐排在同一视觉带。
- **点位局部拥挤**：仅对点图层（`geom_site()`）使用 **`position_spread(side = ..., max_displacement = ...)`**，在不改变源位置的前提下沿径向扇开拥挤标记。
- **为下游锚定预留 `id`**：凡是打算添加基因标签或嵌套结构域的图层，请务必设置唯一的 `id`。无论是 `geom_gene_label(..., layer = "genes")` 还是 `position_follow(layer = "genes")`，都严格通过图层标识与 `feature_id` 读取最终解析出的轨道位置，保证即使切换分道策略或重排窗口，标签和结构域依然牢牢跟随本体基因。

### 理解 `clearance`、`lane_gap` 与 `width` 的物理毫米单位

所有分道间距参数均以**物理毫米**计量，与序列长度或数据单位彻底解耦。例如为基因层设置 `width = 2.4` 与 `position = position_lanes_strand(clearance = 1.5, lane_gap = 1.0)`，意味着骨架边缘与第一道箭头之间留出 `1.5 mm` 净距、每道箭头径向厚度为 `2.4 mm`、相邻堆叠轨道之间间隔 `1.0 mm`。若坐标刻度同样放在外侧（`side = "positive"`），只需把 `clearance` 适当调大（如 `4–5 mm`），就能让外侧基因干净跨越刻度数字，绝不互相压叠。

### 理解 `feature_id`、链向规范化与无链特征

将外部 GFF3 或 GenBank 注释导入弦图时，两个不起眼的数据细节最容易导致箭头方向异常或标签挂接失败：

- **非标准链向符号：** 某些工具输出 `1`/`-1`、`"forward"`/`"reverse"` 或 `NA`。绘图前应统一整理为规范的 `"+"`、`"-"` 与 `"."`（`read_gff3()` 会自动完成转换）。对于串联重复、CpG 岛等本身无转录方向的特征，请保留 `"."`，让 `position_lanes_strand()` 将其置于中性轨道，而不误加方向含义。
- **跨转录本或跨窗口的重复 `feature_id`：** 任何参与标签绑定或 `position_follow()` 的行都必须拥有唯一键。若同一张图展示了同一条序列的两个显示窗口（存在 `instance_id`），请组合使用 `(instance_id, feature_id)` 或在父基因层与子标签/结构域层中同时映射 `instance_id`，确保每一份副本的标注精准对应各自箭头。

## 综合实战：三条真实噬菌体基因组的弦图 {#compare}

现在将骨架排序、正负链分道、半透明一致性连带、切线序列名与局部标度整合到一起，使用 `genome_comparison_example` 中的三条完整噬菌体基因组（`MT108731.1`、`MT118296.1`、`OQ646790.1`）绘制一张贴近真实科研分析的弦图：

{{example:chord-intermediate}}

支撑这张真实数据图清晰可读的四项关键决策是：

1. **先筛选再作图：** 通过 `dplyr::filter()` 保留较长的编码区（`>= 1200 bp`）与较强的 BLAST 比对（`identity_pct >= 85`），让总览聚焦于保守宏结构。
2. **严控图层绘制顺序：** 依次叠加 `geom_link_ribbon()` → `geom_seq_arrow()` → `geom_gene()`（配合 `position_lanes_strand()`），保证骨架箭头与基因始终清晰压在连带之上。
3. **用图层 `id` 与 `scale_for()` 隔离两套填色：** 分别命名 `id = "hits"` 与 `id = "genes"`，即可让连续一致性填色（`scale_fill_identity_pct()`）和离散链向填色（`scale_fill_strand()`）各自独立生成图例、互不干扰。
4. **切线标签与自动取景：** `label_layout_fixed(orientation = "tangent", offset = 5)` 让序列名称沿圆弧切线优雅贴合，再配合 `coord_chord(fit = "labels")` 杜绝边缘裁切。

这套组合机制完全无需改动，就能平滑扩展到更多基因组与高密度避让标签场景。
