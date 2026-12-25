因为在桑基双列图中每条序列都会镜像出现两次（查询列一次、目标列一次），清爽的**骨架形态**与克制的**刻度排版**所带来的清晰度收益也会翻倍。如果在杂乱的双列四面全都画满深色粗刻度，画面很快就会被墨迹淹没；反之，将合适的 `geom_seq(shape = ...)` 与定向 `guide_seq_axis(sequences = ...)` 及切向跟随刻度旋转搭配起来，就能立刻呈现教科书级的干净读感。

## 在镜像双列上对比四种骨架轮廓 {#shapes}

`ggchord` 在查询列与目标列上完全一致地支持全部四种标准骨架形态，且绝不改变线性 `1..L` 坐标对齐。下面在同一组双序列布局上并排比较 **`shape = "line"`**、**`shape = "band"`**、**`shape = "double"`** 与 **`geom_seq_arrow(..., marker_count = 3)`**：

{{example:sankey-backbone-shapes}}

根据你想突出的生物学重点选用对应轮廓：

- **`shape = "line"`（左上）：** 纤细的单线脊骨，为中央走廊、分链基因车道与外挂轨带留出最大空白——密集多基因组图最推荐的克制选择。
- **`shape = "band"`（右上）：** 具有物理宽度 `thickness`（`mm`）的实心色带，内部响应 `fill` 填充、外框响应 `colour` 描边。适合直接把染色体类别、序列身份或焦点强调编进骨架本身。
- **`shape = "double"`（左下）：** 绘制平行双链线条以显式象征双链 DNA（`thickness = 2.6 mm` 可让双链在左右两列上都清晰分开不粘连）。
- **`geom_seq_arrow(..., marker_count = 3)`（右下）：** 沿每条骨架均匀重复绘制 3 枚方向箭头，让读者即便在中段被密集流带或注释遮蔽时也能一眼看清 `1 → L` 方向。

牢记属性分工：**一维线条（`"line"`、`"double"`、`geom_seq_arrow()`）只响应 `colour`，而填充多边形（`"band"`）内部响应 `fill`**（`colour` 仅画外描边）。给 `shape = "line"` 映射 `fill = seq_id` 不会出现任何变色效果。

## 用 `guide_seq_axis(sequences = ...)` 只高亮焦点序列坐标轴 {#subset}

在将 **`Focal`** 对比至 **`Partner`** 的桑基图里，给每条序列都印上同样深粗的刻度只会平添冗余墨迹。在 `scale_seq_continuous()` 中传入 **`guide_seq_axis(sequences = "Focal", side = "negative", theme = ...)`**，即可**只**在 `Focal` 上绘出暖赤陶色高亮刻度，同时让 `Partner` 保持干爽无刻度：

{{example:sankey-axis-subset}}

记牢 `guide_seq_axis()` 的严格校验契约：**局部 `theme = theme(...)` 只接受标准 ggplot2 坐标轴元素——`axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text` 与 `axis.title`**（绝不接受 `ggchord.axis.*`）。在竖排 `axis = "y"` 中设 `side = "negative"` 会把高亮标尺安全安放在远离走廊流带的外侧（镜像双列上的两份 `Focal` 副本会同步获得一致的高亮刻度）。

## 在弯曲轨道上对比 `"horizontal"`、`"parallel"` 与 `"perpendicular"` 刻度朝向 {#orientation}

`R/coord-sankey.R` 内部有一处相当讲究的几何细节——**`ggchord_sankey_bent_ticks()`**：一旦 `curvature != 0`，自动刻度会按物理单位重新计算局部法向量并紧贴可见曲线切线旋转，包括首尾端点！下面在弯曲的 `48,000 bp` / `36,000 bp` 轨道上并排对照 **`orientation = "horizontal"`**、**`"parallel"`** 与 **`"perpendicular"`**：

{{example:sankey-axis-orientation}}

逐一观察三幅图，挑出最契合你数据密度的朝向：

- **`orientation = "horizontal"`（左图）：** 不管轨道怎么弯曲，数字始终水平直立，符合标准 Y 轴阅读习惯；只需给短序列留足纵向高度，防止相邻带逗号长数字（`40,000`）互相贴近。
- **`orientation = "parallel"`（中图）：** 让刻度文字贴着可见弯轨切线顺排（并自动保持正读不倒立），因此 `"parallel"` 占宽最小，最适合修长、弯曲或外侧边距紧凑的轨面。
- **`orientation = "perpendicular"`（右图）：** 让数字垂直法向向外伸展，在短数值（`1`、`50`、`100`）时尤为利落；但面对 `48,000` 这类宽数字会更明显地向两侧外探。

凡序列超过 `10,000 bp`，配合 `scale_seq_continuous(labels = scales::label_number(scale = 1e-3, suffix = " kb"))` 把 `48,000` 缩短为 `48 kb`，在任何朝向下都能立刻削减近一半占宽！

## 把刻度安放在远离流带与外挂轨带的安全一侧 {#side}

竖向骨架（`axis = "y"`）天然带有左右两侧：**`side = "negative"`**（左侧）与 **`side = "positive"`**（右侧）。由于流带通常从左列向右（`positive` 侧）流出、自左向右（`negative` 侧）落入右列，排布刻度时建议留意两点：

1. **有意识地选择 `guide_seq_axis(side = "negative")` 或 `"positive"`：** 当外翼挂有长基因描述（如 `case-sankey.R`）时，把柔和浅色刻度放在不易冲突的一侧并适当稀疏断点（`breaks = pretty_breaks(4)`），能大幅减少撞字风险。
2. **纯拓扑示意图干脆隐藏冗余刻度：** 在专门演示支系分组、`column_gap` 或流带路由的图中（如 `sankey-column-gap`、`sankey-groups-gap`），使用 `scale_seq_continuous(guide = "none")` 收起多余数字，底层坐标映射依然 100% 精确生效。

## 桑基图骨架与坐标轴参数速查表 {#axis-table}

| 控制参数 | 所属函数 | 关键取值 / 单位 | 视觉结果 |
| --- | --- | --- | --- |
| `shape` | `geom_seq()` | `"line"`、`"band"`、`"double"` | 切换镜像双列骨架形态 |
| `thickness` | `geom_seq()` | `mm`（标量或命名 `seq_id`） | 控制 `"band"` 宽度或 `"double"` 间距 |
| `marker_count` | `geom_seq_arrow()` | 正整数（如 `3`） | 沿每列重复绘制方向箭头数量 |
| `sequences` | `guide_seq_axis()` | `seq_id` 字符向量 | 限定仅在选中序列上渲染刻度 |
| `side` | `guide_seq_axis()` | `"positive"`、`"negative"`、`"auto"` | 选择标尺刻度停靠在哪一侧 |
| `orientation` | `guide_seq_axis()` | `"horizontal"`、`"parallel"`、`"perpendicular"` | 控制直线或弯轨上刻度文字旋转 |
| `theme` | `guide_seq_axis()` | `axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text`、`axis.title` | 局部定制选中轴样式 |

## 常见骨架与刻度陷阱排查 {#axis-troubleshoot}

- **`guide_seq_axis(theme = ...)` 报不支持的元素名：** 仅允许使用标准 ggplot2 轴元素名（`axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text`、`axis.title`），绝不可写 `ggchord.axis.*`。
- **给 `geom_seq(shape = "line")` 映射 `fill = seq_id` 无变化：** 线条只读 `colour`；如需填充矩形色带请改用 `shape = "band"`。
- **方向箭头被高密度同源流带盖住：** 在 `geom_seq_arrow()` 中调大 `marker_count = 3`，并确保骨架层写在 `geom_link_ribbon()` *之后*。
- **宽刻度标签撞上外侧基因描述：** 把标签格式化为千碱基（`scales::label_number(scale = 1e-3, suffix = " kb")`），或在 `scale_seq_continuous()` 中减少 `breaks` 数量。
- **弯轨（`|curvature| > 0.30`）端点刻度倾斜别扭：** 把 `curvature` 收敛至 `0.10–0.20`，并对照 `orientation = "horizontal"` 与 `"parallel"` 挑出最顺眼的读数角度。

## 用 `shape = "band"` 让镜像骨架直接承载分类图例 {#band-semantics}

在涉及多个**分类群、宿主属或质粒复制子类型**的跨物种比较中，把细线换为 **`geom_seq(shape = "band", thickness = 3.2, colour = "grey25")`**，能让镜像双列本身化作一目了然的语义色条。由于查询端与目标端共享严格对应的 `fill` 色值，哪怕站在学术会议室最后一排，观众也能瞬间分辨同组内匹配（两端同色）与跨组水平转移（两端异色）。唯独记得：一旦在 `geom_seq()` 上启用 `fill` 映射，请务必用 `scale_for(..., layers = "hits")` 隔离连带的连续 `fill = identity_pct` 标度，防止离散骨架配色与连续一致性渐变互相冲突！

## 在基因组坐标上保持清晰可信的端点刻度 {#endpoint-breaks}

区分新手标尺与投稿级标尺的一个细节，是读者能否一眼看清序列真实起止长度：若 `scale_seq_continuous()` 默认刻度只停在整齐的 `20,000`、`40,000`、`60,000`，读者根本猜不出一条噬菌体究竟终止于 `60,000 bp` 还是 `64,323 bp`。配合 `labels = scales::label_comma()` 并确认首尾端点（`1` 与 `L`）完整呈现，能让读者在镜像双列上立即读出真实分子边界。当某条参考轴旁边紧挨着密集基因簇时，适当减少断点数量或改为 `orientation = "parallel"`，即可让端点数字清爽落位而不蹭到 CDS 箭头。

## 为什么 `geom_seq_arrow()` 图层顺序保护了翻转线索 {#arrow-order}

在 `+` 图层链中，请始终把 `geom_seq_arrow()` 写在 `geom_link_ribbon()` 与 `geom_seq_region()` 的*后面*。一旦半透明黄色连带盖在了骨架箭头之上，`pos = L` 尖头对比度就会骤降，读者很容易漏掉某条基因组关键的 `orientation = -1` 反向翻转信号。面对厚重连带和密集基因组时，顺手加上 `marker_count = 3`，就能确保重复方向箭头在每个无遮挡间隙里清晰可见。

## 用 `marker_count` 与 `linewidth` 均衡长短骨架的方向标记密度 {#marker-balance}

当把 `64 kb` 噬菌体与 `32 kb` 噬菌体并排放在同一列时，统一设置 `marker_count = 3` 会让短骨架上的方向箭头明显比长骨架排得更密。想在长度不一的分子之间保持克制统一的视觉节奏，可将 `geom_seq_arrow()` 保持纤细（`linewidth = 1.0–1.2`）：较短序列只需保留**默认单个终端箭头（`marker_count = 1`）**，而仅在修长弯曲或被密集流带遮蔽的长骨架上启用 `marker_count = 3`，确保读者在中段也能随时辨认方向。

## 在亮色印刷主题与深色演示主题之间核查刻度对比度 {#tick-contrast}

每当把成图从 `theme_ggchord_publication()` 切换至 `theme_ggchord_dark()` 时，务必重新检查 `axis.line` 与 `axis.text` 的明暗对比度：深石板灰底色会瞬间吞没默认深灰刻度，此时只需在 `guide_seq_axis(theme = ...)` 内局部提亮即可（例如 `axis.line = element_line(colour = "grey75")`、`axis.text = element_text(colour = "grey85")`）。把配色修正严格限定在 `guide_seq_axis()` 局部导引主题内，既清晰易读又不破坏其余图层的协调样式。

同时别忘了合理设置 `geom_seq(shape = "double")` 的厚度（推荐 `2.4–2.8 mm`）：过窄时双链平行线条会在缩小的 PDF 缩略图里粘合在一起，失去双链 DNA 的直观辨识度。
