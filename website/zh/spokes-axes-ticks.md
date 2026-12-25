在 `coord_spokes()` 中，每条辐条都是一根沿各自罗盘角度向外延伸的独立标尺，因此**骨架形状**与**坐标刻度文字朝向**对可读性的影响远比水平的 `coord_collinear()` 更大。一种在 12 点钟方向清爽利落的刻度风格，如果直接套到 3 点钟方向的斜轴上就可能撞上自己的骨架——唯有理解 `geom_seq()`、`geom_seq_arrow()` 与 `guide_seq_axis()` 的几何规律，才能把每根标尺画得像印刷手册一样精致。

## 在辐条上选用四种骨架形状 {#shapes}

`ggchord` 为放射辐条提供了多种共享同一 `1..L` 坐标系的骨架轮廓。下面在同一组三辐星图上并排比较 **`shape = "line"`**、**`shape = "band"`**、**`shape = "double"`** 以及 **`geom_seq_arrow(..., marker_count = 3)`**：

{{example:spokes-backbone-shapes}}

根据你想传达的生物学重点选择对应骨架：

- **`shape = "line"`（左上）：** 干净的单线标尺，最适合挂载多条外挂轨带、或本身已经铺满彩色同源连带与 CDS 箭头的密集图面，能在轴线两侧留出最大空白。
- **`shape = "band"`（右上）：使用 `"band"` 呈现** 具有物理宽度 `thickness`（单位 `mm`）的实心色带，支持 `fill` 填充映射与独立的边框描边 `colour`。适合用颜色区分序列身份、染色体类别，或突出焦点分离株（见 `3.4.3`）。
- **`shape = "double"`（左下）：使用 `"double"` 呈现** 显式绘制双平行链以表达双链 DNA 语义。在 `coord_spokes()` 上展示短病毒或质粒扩增子的链结构时非常直观（`thickness = 2.6 mm` 可让两条平行线清晰分开而不粘连）。
- **`geom_seq_arrow(..., marker_count = 3)`（右下）：** 沿辐条全长重复绘制 3 个方向箭头，而非只在最外端画一个尖头。当长基因组局部被密集连带或注释覆盖时，中途重复的方向标记能让读者无需追到末端也立刻看清 `1 → L` 的行进方向。

务必分清几何属性归属：`shape = "line"`、`"double"` 与 `geom_seq_arrow()` 属于一维线条，只响应 **`colour`**；而 `"band"` 属于填充多边形，内部响应 **`fill`**（`colour` 仅控制外轮廓线）。给 `"line"` 映射 `fill = seq_id` 不会产生任何颜色变化。

## 用 `guide_seq_axis(sequences = ...)` 强调或精简指定辐条刻度 {#subset}

当一条焦点序列（`Focal`）与两条伙伴谱系（`Partner_1`、`Partner_2`）配对比较时，给三条辐条全都画上同样深色的刻度尺往往显得多余且杂乱。在 `scale_seq_continuous()` 中传入 **`guide_seq_axis(sequences = "Focal", side = "positive", theme = ...)`**，即可**只**在 `Focal` 上显示刻度，并把它单独染成醒目的赤陶色，引导视线直奔核心坐标参考系：

{{example:spokes-axis-subset}}

记牢一条由 `ggchord` 内部 `guide_seq_axis()` 严格校验的规则：**它的局部 `theme = theme(...)` 只接受标准 ggplot2 坐标轴元素——`axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text` 与 `axis.title`**（绝不接受 `ggchord.axis.*` 名称）。将局部样式限定在这五个元素内，就能精准定制某根辐条的轴线颜色、刻度粗细、长度和粗体标签，而完全不惊动全局主题或其他轨带坐标轴。

你也可以一次点亮多条辐条，例如 `sequences = c("Focal", "Partner_1")`，或者叠加两个独立的 `guide_seq_axis()` 调用，为焦点轴赋予醒目高亮的同时给伙伴轴保留柔和浅灰刻度。即便隐藏了某条伙伴辐条的刻度视觉元素，它底层的 `1..L` 坐标映射依然完整有效，丝毫不影响连带、基因或轨带的精准落位。

## 对比 `"horizontal"`、`"parallel"` 与 `"perpendicular"` 三种刻度朝向 {#orientation}

由于辐条指向圆周全部 `360°` 方位，刻度文字的旋转方式直接决定了它与骨架的贴合程度。下面在同一组三条真实量级序列（`48,000`、`36,000`、`42,000 bp`）上对比 **`orientation = "horizontal"`**、**`"parallel"`** 与 **`"perpendicular"`**：

{{example:spokes-axis-orientation}}

选定默认朝向前，务必同时检查 12 点钟与 4/8 点钟位置的读数表现：

- **`orientation = "horizontal"`（左图）：** 让所有数字保持水平直立，读者无需歪头。在竖直的 12 点钟辐条上，它就像教科书里的标准 Y 轴一样端正；但在 4 点与 8 点斜轴上，带千分位的宽数字（如 `40,000`）需要更宽松的径向间隔，以免相邻刻度互相靠拢。
- **`orientation = "parallel"`（中图）：** 让数字顺着辐条切线平行排列（左侧半圆会自动翻转保持正读不倒立）。这种紧凑排版能让密集刻度贴合长斜轴而不伸进邻近扇区，特别适合 `length` 达到 `50–200 kb` 的真实基因组（如 `spokes-intermediate` 与 `case-radial`都最契合这种顺轴阅读感）。
- **`orientation = "perpendicular"`（右图）：** 让每个数字垂直于辐条法向向外伸展，形似自行车轮辐。在刻度数字简短且稀疏（如 `0`、`50`、`100`）时尤为利落；但如果数值宽达 `48,000`，则会占用可观的扇区横向宽度。

凡是序列长度超过 `10,000 bp`，都强烈建议把 `scale_seq_continuous(labels = scales::label_comma())`（或千碱基格式 `label_number(scale = 1e-3, suffix = " kb")`）与显式 `breaks` 搭配使用。把 `48,000` 精简为 `48 kb`，无论选用哪种朝向都能立刻将刻度占宽缩减近一半！

## 把刻度安放在远离连带与外挂轨带的一侧 {#side}

每条辐条都带有局部有符号法向（`"positive"` 与 `"negative"`）。在竖直朝上的 `0°` 辐条上，`"positive"` 指向左侧/逆时针方向，`"negative"` 指向右侧/顺时针方向，其余角度则随辐条同步旋转。在 `guide_seq_axis()` 中显式指定 **`side = "positive"`** 或 **`side = "negative"`**，就能让刻度文字牢牢躲开外挂 GC% 轨带（`layout_track()`）或主同源连带。

建议按下面两条简单法则分配辐条两侧的空间：

1. **一侧给主刻度，另一侧给轨带或基因标签：** 例如若把 `layout_track("gc", side = "positive")` 挂在辐条正侧，就把主序列刻度放到 `side = "negative"`，确保数字绝不扎进轨带基线或面积填充内部。
2. **结构概览图可干脆隐藏冗余刻度：** 在纯粹展示支系布局或连带走线的拓扑图（如 `spokes-ribbon-routes`、`spokes-hub-sizes`）里，用 `scale_seq_continuous(guide = "none")`（即 `guide = "none"`）去掉多余墨迹会让焦点几何更加纯粹——底层坐标映射依然完全保留。

## 骨架与坐标轴控制参数速查表 {#axis-table}

| 控制参数 | 所属函数 | 关键取值 / 单位 | 视觉变化 |
| --- | --- | --- | --- |
| `shape` | `geom_seq()` | `"line"`、`"band"`、`"double"` | 切换每条辐条骨架轮廓 |
| `thickness` | `geom_seq()` | 数值（`mm`，标量或按 `seq_id` 命名） | 控制 `"band"` 宽度或 `"double"` 间距 |
| `marker_count` | `geom_seq_arrow()` | 正整数（如 `3`） | 沿辐条重复绘制的方向箭头数量 |
| `sequences` | `guide_seq_axis()` | `seq_id` 字符向量 | 限定仅在选中辐条上绘制刻度 |
| `side` | `guide_seq_axis()` | `"positive"` / `"negative"` / `"auto"` | 选择标尺刻度停靠在辐条哪一侧 |
| `orientation` | `guide_seq_axis()` | `"horizontal"`、`"parallel"`、`"perpendicular"` | 设定刻度文字相对辐条角度的旋转方式 |
| `theme` | `guide_seq_axis()` | `axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text`、`axis.title` | 局部定制选中辐条的坐标轴样式 |

## 常见骨架与刻度问题排查 {#axis-troubleshoot}

- **在 `guide_seq_axis(theme = ...)` 中误传 `ggchord.axis.*`：** 须替换为标准 ggplot2 轴元素名（`axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text`、`axis.title`），否则 `ggchord` 局部导引主题会直接报错拦截。
- **给 `geom_seq(shape = "line")` 或 `geom_seq_arrow()` 映射 `fill` 无变化：** 一维线条仅识别 `colour`；如需填充色带与独立外框，请切换至 `shape = "band"`。
- **斜向长辐条上的刻度文字互相拥挤：** 先将 `labels` 改为千碱基简写（`scales::label_number(scale = 1e-3, suffix = " kb")`），或切换至 `orientation = "parallel"` 让长数字贴着辐条顺排，不再斜刺进相邻扇区。
- **方向箭头被半透明连带遮盖：** 在 `geom_seq_arrow()` 上调大 `marker_count = 3`（或 `4`），并把骨架层放在 `geom_link_ribbon()` *之后*叠加，确保方向标记始终清晰锐利地浮在连带之上。

## 在长度悬殊的真实辐条间优雅格式化刻度数字 {#mixed-breaks}

真实比较图里最常遇到的棘手情形，是 `64,323 bp` 的 `MT108731.1` 与 `32,090 bp` 的 `MT118296.1` 同框展示。采用默认自动断点时，长辐条可能打印 `0, 20000, 40000, 60000`，短辐条则打印 `0, 10000, 20000, 30000`——单看没问题，但一串带逗号的零堆在 4 点与 8 点斜轴上会显得拥挤喧闹。只要统一传入 `scale_seq_continuous(labels = scales::label_number(scale = 1e-3, suffix = " kb"))`，`40,000` 立刻压缩成利落的 `40 kb`，文字占宽直接减半，同时跨辐条的数值尺度依旧完全可比。此外请牢记：`ggchord` 严格采用**一基闭区间升序坐标（`1..L`）**，切勿为了视觉好看强行把起点刻度伪造改写为 `0` 而偏离 `pos = 1`。

## 焦点轴精标、伙伴轴留白的组合策略 {#dual-guides}

在“一条焦点基因组对比五条伙伴谱系”的图中，给六根辐条画满同样醒目的刻度线往往只会制造阅读负担。更克制的做法是通过 `scale_seq_continuous()` 中的 `guide_seq_axis()` 只在焦点轴上渲染粗体赤陶色（`#B54F39`）的 `axis.line`、`axis.ticks` 与 `axis.text`，让读者沿着查询序列快速读出确切位置；其余伙伴辐条则只保留干脆利落的骨架箭头与末端 `geom_seq_label()` 登录号。记住，隐藏次要辐条的刻度墨迹并不会丢弃任何几何映射——它们底层的线性坐标换算依然百分之百精确有效。

## 为何骨架图层顺序直接决定成图锐利度 {#draw-order}

与所有 `ggplot2` 图形一致，`ggchord` 严格按照 `+` 链从下往上的先后顺序叠加渲染。在 `coord_spokes()` 中，务必遵循这一黄金顺序：**先画 `geom_seq_region()` 底带与 `geom_link_ribbon()` 连带，再画 `geom_seq()` 或 `geom_seq_arrow()` 骨架，最后叠加 `geom_gene()` 与各类标签**。如果不小心把 `geom_seq_arrow()` 写在 `geom_link_ribbon()` 之前（且 `geom_gene()` 之前），半透明同源带就会直接蒙在 `pos = L` 箭尖之上，不仅冲淡序列身份色，还会让原本一目了然的反向翻转箭头（`-1`）变得难以辨认。
