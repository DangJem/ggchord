当两张或更多面板展示相同序列或基因类别时，相互独立的面板标度会带来双重风险：要么每张面板各自为政地发明一套配色，要么重复出现的图例吞掉大半画布。`ggchord_fusion()` 将**视觉标度训练**（决定哪些图层共享同一个映射定义域）与**图例收集**（决定已完成的图例框放在画布何处、如何合并）清晰分开。理解这两部分机制，才能让跨任意坐标系的共享图例在数学和视觉上都诚实可信。

## 在选定图层间联合训练一条颜色标度 {#colour}

假设 `reference` 表包含序列 `A`（100 bp）与 `B`（80 bp），分别在 `coord_chord()` 与 `coord_collinear()` 中各绘制一次，且两张图的 `geom_seq_arrow(aes(colour = seq_id))` 都声明了图层 ID `id = "backbone"`。若要强制这两个图层共享同一个经过联合训练的 `scale_colour_sequence()` 定义域——即使后续某张面板新增了额外序列或只展示子集——只需构造一张包含列表列 `panel_path` 与字符列 `layer_id` 的目标表。

{{step:fusion-scales-and-guides:targets}}

把 `scale_for(scale_colour_sequence(), layers = members)` 加到 Fusion 根对象后，系统会探测列表中的每个目标图层，在调色板映射前收集各自经变换后的观测值，冻结它们的并集定义域，再把这条锁定后的标度注入每一个参与图层。最终成图里，被收集到右侧的单一图例在弧形视图与横向直链视图中为 `A` 和 `B` 赋予完全一致的颜色。

{{example:fusion-scales-and-guides}}

留意 `panel_path` 与 `layer_id` 的分工：即使两张不同面板里的图层都叫 `"backbone"`，坐标对 `("arc", "backbone")` 与 `("rows", "backbone")` 也能把它们无歧义地区分开来。跨面板 `scale_for()` 支持原生连续与离散标度（`ScaleContinuous`、`ScaleDiscrete`），但拒绝分箱标度（`ScaleBinned`）以及位置作用域（`y` 或 `tracks`）。若两个被选中图层在同一视觉美学上映射了携带冲突 `unit` 或 `units` 属性的列，`ggchord_fusion()` 会立即停止，避免错误合并量纲不相容的数据。

## 理解 `guides` 的三种收集策略 {#policies}

`ggchord_fusion()` 的 `guides` 参数决定了局部子图图例与根级共享图例之间的边界：

| `guides` 取值 | 行为说明 | 适用场景 |
| --- | --- | --- |
| `"auto"`（默认） | 允许上层父 Fusion 收集本组合的外侧图例 | 需要继续嵌入更大面板树的可复用子组合 |
| `"collect"` | 将子图符合条件的外侧图例收集到根级共享图例框，并对完全相同的键去重 | 共享统一图例的常规并排图或网格图 |
| `"keep"` | 维持硬性的局部边界；子图图例留在自身面板内，绝不被上层拉走 | 相互独立的子图或含有冲突图例的面板 |

两个被收集的图例框只有在这**三项条件全部一致**时才会合并为一个共享图例：目标方位 `side`（`top`、`bottom`、`left`、`right`）、已训练的标度语义（标题、美学变量、范围、变换、刻度与标签）以及最终图形签名。仅凭图例标题相同，绝不足以合并两个图例。

## 标题冲突时的自动保护机制 {#conflict}

设想两张面板都把填充图例命名为 `"Kind"`，但第一张映射的是 `CDS` 与 `tRNA`，第二张映射的是 `Promoter` 与 `Terminator`。盲目合并或丢弃其中之一，都会让一半彩色箭头失去解释。在图例收集阶段，`ggchord_fusion_collect_guides()` 会两两比较来自不同面板、共享同一视觉通道与标题的图例框：一旦发现它们的标度定义不一致，系统便会自动把这两侧的图例恢复回各自面板的**局部位置**，而不是将它们剥离到根级。

{{example:fusion-guides-modes}}

仔细观察上图：尽管根级显式请求了 `guides = "collect"`，两个 `"Kind"` 图例依然稳妥地停留在各自面板右侧。如果你确实希望只保留一个涵盖全部四个类别的合并图例，就应当通过 `scale_for(scale_fill_manual(...), layers = target_table)` 为两个图层提供包含完整四项 `limits` 的共享标度，让两者真正共享同一定义域与同一条诚实图例。

## 用根级 `theme()` 与 `legend.position` 控制停靠位置 {#legends}

要将收集后的外侧图例统一移动到整幅组合图的底部、顶部、左侧或右侧，只需在 `ggchord_fusion()` 根对象上添加 `theme(legend.position = "bottom")`（或 `"top"`、`"left"`、`"right"`）。如果某张子图内部显式使用了 `inside` 内置图例（例如 `legend.position = c(0.8, 0.2)`），收集器会把它安全地留在面板内部（`reason = "local_inside"`），因为它不属于外侧停靠槽。而在根级设置 `theme(legend.position = "none")` 会隐藏根级收集到的图例框，同时仍尊重子图显式声明的 `"keep"` 边界。

当多个收集框在同一侧排列时，`ggchord_fusion_shared_guides()` 会用毫米精确测量每个图例 grob 的物理宽高，并在超出单行或单列可用长度时以 4–5 mm 间距自动换排。如果单个原生图例本身就超过了画布对应边长减去 8 mm（`canvas - 8`），Fusion 会直接停止并提示修改原生图例排版（例如用 `guide_legend(nrow = 2)` 分行或切换为横向排列）。

## 根级跨面板连带的联合样式 {#root-ribbons}

除了收集子图图例外，Fusion 组合还可以在自身的根级 `geom_link_ribbon()` 或 `geom_link_line()` 图层上训练标度——例如用 `scale_fill_identity_pct()` 按 `identity_pct` 为所有跨面板桥梁统一着色。只要根级存在 `identity_pct` 色标，`ggchord_fusion_identity_guide()` 就会测量刻度文字（`0, 50, 80, 90, 95, 100`）的真实字体尺寸，并选用不会挤碰标签的默认色条长度（空间允许时横向 `>= 100 mm`、纵向 `>= 85 mm`）。在紧凑的多面板导出中，若需要锁定手工指定的图例键宽与色条长度，可搭配 `render_policy(mode = "fixed")`，具体做法可见六面板旗舰案例。


## `ggchord_fusion_guide_semantics()` 如何判定两个图例是否等价 {#semantics}

在决定两张子图剥离出来的图例能否合并为一个共享图例框时，Fusion 绝不满足于只比较标题文字。`ggchord_fusion_guide_semantics()` 会为每个候选图例提取一份完整的结构化契约，涵盖三部分事实：
1. **视觉通道**：剥离内部 `ggchord_scope_<n>_` 前缀后的原始美学名（如 `colour`、`fill`、`linewidth` 等）。
2. **标度定义**：离散或连续类型、`limits` 范围、映射后的 `breaks`、连续变换 `transform` 名称以及格式化后的 `labels`。
3. **映射变量与单位**：所有参与该图例的图层（`show.legend != FALSE`）的表达式标签，以及底层数据列上附加的 `unit`、`units` 或 `measure` 属性。

只有当两个图例的停靠方位 `side`、上述语义列表以及最终图形 grob 签名（忽略 grid 自动生成的节点名）**完全一致**时，`ggchord_fusion_shared_guides()` 才会将它们去重合并为单一图例。只要存在哪怕一处差异——例如两张面板都叫 `"Score"`，但一张跨越 `0..100`、另一张只跨越 `50..100`——两侧就会自动保留各自独立的局部图例框，杜绝读者按错误标度误读颜色值。

## 图例收集排障与常见误区速查 {#guide-debug}

当收集后的图例出现重复、未合并或报错时，可直接对照下表定位：

| 现象 | `R/fusion.R` 中的根因 | 干净的修复方式 |
| --- | --- | --- |
| 看起来一模一样的 `seq_id` 图例出现两次 | 子面板的 `limits`、`drop` 或因子顺序存在细微差异 | 通过 `scale_for(scale_colour_sequence(), layers = members)` 共享定义域，或统一设置 `drop = FALSE` 与相同 `limits` |
| 根级设了 `guides = "collect"`，图例仍留在子图内 | 相同标题与美学映射了不相容标度（`reason = "conflicting_scale"`） | 为不同含义修改各自标题，或通过 `scale_for()` 统一两层的完整定义域 |
| 某子图图例一直钉在图框内部角落 | 子图使用了 `legend.position = c(x, y)`（`reason = "local_inside"`） | 若希望被根级收集，将子图改为外侧方位（`"right"`、`"bottom"`） |
| 报错：`a collected legend exceeds the canvas` | 单个图例的物理宽高超过了 `canvas - 8 mm` | 用 `guide_legend(nrow = 2)` / `ncol = 2` 分行、精简标签或增大导出画布尺寸 |
| 报错：`cross-panel guide boxes overlap` | 两个显式外侧图例框在较窄画布下发生重叠 | 在根级用 `theme(legend.position = "bottom")` 将收集图例统一收拢到同一边缘 |

当组合图中同时存在 `identity_pct` 连续色条与离散 `Sequence`、`Strand` 图例时，可检查 `export_ggchord_layout(comp, stages = "geometry")$geometry$guide_layout` 中的诊断信息（包括 `report$local_guides` 与 `report$collected`），明确核实哪些图例成功合并、哪些保持局部。透明可审计的图例归属机制，能从根源上杜绝密集多基因组图里肉眼极易漏看的标度矛盾。


## 共享图例与局部图例的实用判断准则 {#rule-of-thumb}

在交付任何多面板组合图之前，不妨站在读者视角逐一审视每一条颜色、填充与线宽通道：只要两张面板表达的是同一个生物学概念（相同登录号、相同链方向约定或相同相似度梯度），就务必用 `scale_for()` 显式绑定，让读者只对照一个统一图例；若两张面板编码的是截然不同的分类体系，则应赋予明确区分的标题并保留 `guides = "keep"`，或让冲突保护机制把各自图例稳稳留在对应面板身旁。信息清晰永远比硬省几毫米留白更重要。
