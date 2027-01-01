把放大窗口紧紧卡在目标区间上，往往会裁掉读者理解基因组背景所需的两侧侧翼基因；但若直接把总览图的高亮框本身放大，又会误导读者以为整段背景区都是真正的目标区间。`fusion_magnify_auto()` 将**高亮的目标关注区**（`region`）与**展示的上下文窗口**（`expand`）严格分开，支持通过 `detail` 回调函数安全微调派生图，还支持用 `detail_coord` 切换坐标系——包括一次性放大多条序列的多个窗口。

## 用 `expand` 增加侧翼上下文同时保持高亮精确 {#padding}

`expand` 参数接受一个以**源坐标单位**（`bp` 或 `aa`）计量的非负整数。设置 `expand = 120` 会在派生细节窗口两端各向外拓展 120 bp（遇到父面板可见边界时自动安全截断），而**不会扩大总览图上的红色高亮框**——它依然精确锁定在 `340–490 bp`。一旦任一侧外扩触及序列端点，`export_ggchord_layout()` 就会记录 `window_status = "expand_clipped"`，让你明确知道请求的上下文是否被截断。

在下例中，`connector = "border"` 配合 `linetype = "dashed"` 从 `340–490 bp` 高亮区引出清晰的虚线包络，直连下方 `220–610 bp` 扩展细节面板的外框；同时 `detail` 回调函数更新了派生面板标题，却完全没有触碰任何已注册的源坐标。

{{example:fusion-magnify-padding}}

这种视觉层级非常直观：读者先在全基因组上锁定红色核心区间（`340–490 bp`），顺着虚线框落入更宽的局部邻域（`220–610 bp`），立刻就能看清目标基因左右两侧相邻的正向与反向编码箭头。

## 使用 `detail = function(p) ...` 安全编辑派生图 {#editor}

在 `fusion_magnify_auto()` 中，`detail` 必须是一个接收自动派生图 `p` 并返回修改后图形的函数。典型的安全编辑包括更新标题或图注（`labs()`）、调整刻度（`scale_seq_continuous()`）、隐藏重复图例（`theme(legend.position = "none")`）、微调页边距或追加主题样式。但 `fusion_magnify_auto()` 会严格校验回调是否保留了派生的参考数据、`Coord`、`FacetNull` 与窗口布局：若试图在 `detail` 中偷换坐标系或替换 `p$data`，函数会立即报错停止，确保放大桥接绝不会静默偏离来源。

只要在 `level = "auto"` 模式下显式传入了 `detail` 或 `detail_coord`，Fusion 就会自动锁定 **Feature** 契约（`effective_level = "feature"`），而不会意外切换到字符瓦片视图。

## 使用 `detail_coord` 切换坐标系与多行 `region` {#coords}

`detail_coord` 接受任意序列路径坐标系：`coord_collinear()`（默认）、`coord_chord()`、`coord_circular()` 或 `coord_spokes()`。这意味着只需传入一个两行的 `region` 数据框，并设置 `detail_coord = coord_spokes(start_angle = 90, inner_radius = 0.25, fit = "labels")`，就能直接把 `coord_chord()` 总览中的两个同源区间放进 `coord_spokes()` 辐条图细节面板中查看。

{{example:fusion-magnify-coords}}

观察两条绿色放大锥体从弦图弧段笔直向下张开到下方的水平辐条窗口：把 `coord_spokes()` 旋转到 `start_angle = 90` 后，序列 `A` 位于左侧弧段正下方，序列 `B` 位于右侧弧段正下方，两条锥体完全不交叉。在 `detail` 回调里加上 `theme(legend.position = "none")`，既隐藏了细节面板重复的 `seq_id` 图例，又完整保留了右侧的总览图例。

`fusion_magnify_auto()` 中有三条刻意的坐标保护规则值得牢记：
1. **同一序列的重复窗口**：当 `region` 包含两行相同 `seq_id` 时，`detail_coord` 必须是 `coord_collinear()`，因为非共线性布局要求每条弧段对应唯一参考副本。
2. **环形细节视图**：仅当 `region` 选中了单一完整参考序列（`1..L`）时才允许 `detail_coord = coord_circular()`，局部线性窗口不能强行闭合成虚假圆环。
3. **跨环形原点拆分**：单个放大窗口行不能跨越 `L -> 1` 原点——跨原点高亮应拆成 `region` 中的两行（一行截至 `L`，一行从 `1` 开始）。

## 合理选择 `level = "auto"`、`"feature"` 或 `"residue"` {#levels}

`level` 参数决定 `fusion_magnify_auto()` 究竟派生特征窗口视图，还是真实的碱基/氨基酸字符瓦片：

| `level` 取值 | 行为说明 | 适用场景 |
| --- | --- | --- |
| `"auto"`（默认） | 仅当存在真实源映射字符**且**字形物理尺寸放得进目标面板矩形时才显示字符，否则派生 Feature 细节 | 通用放大，短窗口可在空间充裕时自动升级为字符视图 |
| `"feature"` | 始终派生 Feature 序列窗口（即使源图附带了碱基字符） | 展示基因箭头与侧翼上下文的基因座尺度放大 |
| `"residue"` | 强制输出真实字符瓦片；若缺少已核验字符源或显式传入了 `detail_coord` 则立即报错 | 发表级碱基或氨基酸基序特写放大 |

你随时可以在 `export_ggchord_layout(...)$geometry$zoom_regions` 中查看实际生效的级别与判定原因（如 `"glyphs_fit"`、`"glyphs_do_not_fit"`、`"explicit_feature"`、`"feature_editor_or_coord"`），让自动化多尺度脚本完全透明可追溯。


## 跨坐标系放大时布局参数与视觉标度如何继承 {#inheritance}

当 `detail_coord` 在不同坐标族之间切换——例如从 `coord_chord()` 切到 `coord_spokes()`，或从 `coord_circular()` 切到 `coord_collinear()`——`ggchord_magnify_derive()` 只会复制在目标坐标系中依然具有几何意义的布局字段：
- **相同坐标系类型**：`coord_circular()` 保留 `gap` 与 `radius`；`coord_spokes()` 保留 `inner_radius` 与 `curvature`；`coord_collinear()` 保留 `gap`、`align` 与 `curvature`；`coord_chord()` 保留 `gap`、`radius` 与 `curvature`。
- **跨坐标系切换**：互不相容的字段（如弦图的 `radius` 之于线性共线性图）会被刻意舍弃并记录在 `omitted_layout` 中，让目标坐标系计算干净默认值，而不会把角度错误解释成线性距离。

对于视觉美学（`fill`、`colour`、`alpha`、`linewidth`、`linetype`、`shape`、`size`、`stroke`、`fill_from`、`fill_to`），`ggchord_magnify_inherit_scales()` 会调用 `ggchord_fusion_freeze_scale()` 冻结父图已训练的定义域，再挂回细节视图里每一个未改动图层上。这确保了在总览图上代表 `"+"` 链的蓝色基因，即便放大窗口里恰好只剩下 `"+"` 基因而没有 `"-"` 基因，依然会严格保持完全一致的蓝色！

## `detail = function(p) ...` 回调中禁止修改的五条不变量 {#forbidden-edits}

为了捍卫来源完整性，`fusion_magnify_auto()` 会在调用 `detail` 回调前后逐项比对五条硬性不变量：
1. 图形对象仍为合法的序列路径 `ggchord` 图（字符级放大时仍为已注册的 `ggchord_grid_plot`）。
2. `detail$facet` 仍保持 `FacetNull` 未分面状态。
3. `detail$coordinates` 与请求的 `detail_coord` 完全一致。
4. `detail$ggchord$data` 底层参考元数据未被篡改。
5. `detail$ggchord$sequence_layout`（窗口起止与顺序）未被改写。

安全的自定义操作包括 `labs()`、`theme()`、`guides()`、`scale_seq_continuous()`（定制刻度与标签），以及用 `scale_fill_manual()` 或 `scale_for()` 覆盖某条视觉标度。只要确实需要更换不同 `Coord`、启用分面或换入重新过滤的基因表，就请切换至 `fusion_magnify_manual()` 显式声明新视图契约。

## 多窗口 `region` 表与 `domain_type` 坐标域校验 {#multi-window}

当你的分析流水线同时处理离散与连续参考时，建议在向 `fusion_magnify_auto()` 传入的多行 `region` 表中顺带附上可选的 `domain_type` 列（`"cell"` 或 `"point"`）。Fusion 会逐行核验声明坐标域是否与源参考注册坐标域一致，若冲突则立即停止（`region domain_type differs from the source reference`）。如果省略 `to_instance`，派生细节窗口会自动命名为 `"window-1"`、`"window-2"` 等；显式给出可读 `to_instance` 名称（如 `c("locus_A", "locus_B")`）会让坐标轴标签与导出表清晰得多。

另外，当 `expand` 把某端外扩到小于 `1` 或超过 `L` 时，Fusion 会安全截断至可见边界并标记 `expand_clipped = TRUE` 而不是直接报错——这让 `expand` 可以放心用于批量自动化脚本，即便目标基因紧贴基因组起点或末端也不会中断。


## 调优多窗口跨坐标放大的三步工作流 {#tuning-multi}

同时放大不同序列上的两个及以上同源基因座时，建议按以下三个轻快步骤迭代推进：
1. **先核对精确源边界**：在操心配色或标签之前，先对照各序列总长度校验 `region` 与 `expand` 参数；读取 `export_ggchord_layout()` 中的 `window_status`，及时发现任何非预期的边界截断。
2. **用方向与 `start_angle` 消除交叉锥体**：正如前文 `coord_chord()` → `coord_spokes()` 示例所示，适度旋转 `coord_spokes(start_angle = 90)` 或调整 `layout_sequences()` 的序列 `order`，即可在不改变任何生物学坐标的前提下解开交叉的放大锥体。
3. **最后打磨图例留隐**：只要派生细节面板仅仅复用了总览图已解释清楚的颜色分类，就在 `detail` 回调中加上 `theme(legend.position = "none")`，把宝贵画布宽度让给标尺与基因箭头。

坚持“先定坐标、再顺几何、最后修图例”的顺序，可以避免在尚未对齐的窗口上白费工夫微调外观。另外请留意 `expand` 会统一作用于多行 `region` 表的每一行；若不同基因座需要不对称的侧翼宽度（例如启动子上游留 100 bp、下游跨越操纵子留 400 bp），直接在 `fusion_magnify_manual()` 中显式写出各自窗口的 `start` 与 `end` 即可。
