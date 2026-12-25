在环形质粒图或细菌染色体图上，**骨架形态**与**刻度朝向**早在读者看清任何基因名之前就奠定了整图的气质。双链轨道让人一眼认出环状质粒 DNA；外置刻度把环内完整让给优先分道基因；而精简的 `kb` 格式则避免长串千分位数字在 `360°` 圆周上互相拥挤。

## 对比四种环形骨架轮廓 {#shapes}

`ggchord` 在闭合圆环上无缝支持全部四种标准骨架形态，且完整保留相同的 `1..L` 坐标。下面并排比较 **`shape = "line"`**、**`shape = "band"`**、**`shape = "double"`** 与 **`geom_seq_arrow(..., marker_count = 4)`**：

{{example:circular-backbone-shapes}}

按你的科研表达重点选用轮廓：

- **`shape = "line"`（左上）：** 纤细克制的单线环，最适合同心多环比较（`3.6.9`）或内外挂满多层轨带的细菌染色体。
- **`shape = "band"`（右上）：** 具有物理宽度 `thickness`（`mm`）的实心环带，内部响应 `fill` 填充、外框响应 `colour` 描边——非常适合直接把质粒复制子类型或染色体身份编入骨架本身。
- **`shape = "double"`（左下）：** 绘制经典平行双链以象征双链环状 DNA（缩小预览图建议取 `thickness = 2.4–2.8 mm`，确保双链清晰分开）。
- **`geom_seq_arrow(..., marker_count = 4)`（右下）：** 沿圆周均匀盖上 4 枚方向箭头——用来教学复制方向（`ori → ter`）或提示顺时针刻度走向尤为直观！

牢记严格的属性分工：**一维线条（`"line"`、`"double"`、`geom_seq_arrow()`）消费 `colour`，而填充多边形（`"band"`）消费 `fill`**。给 `shape = "line"` 映射 `fill` 不会有任何颜色变化。

## 在 `"positive"` 与 `"negative"` 两侧切换环形刻度 {#sides}

早期 `coord_circular()` 脚本里有人偶尔会把 `"outside"` 或 `"inside"` 猜填进 `guide_seq_axis(side = ...)`。经核对 `R/` 源码，**`guide_seq_axis(side = ...)` 仅接受 `"positive"` 或 `"negative"`**（相对顺时针圆环的有符号局部法向）。下面在 `4,800 bp` 双链质粒上并排对比两者：

{{example:circular-axis-sides}}

直接从默认顺时针圆环上牢记正负侧约定：

- **左图（`side = "positive"`）：** 将刻度线与数字放在圆环**外侧**——适合环内密布重叠 CDS 箭头、启动子或 GC% 面积曲线时使用。
- **右图（`side = "negative"`）：** 将刻度线与数字放在圆环**内侧**——适合环外挂有水平折线标注、引物箭头或外挂定量轨带时使用！

留意：一旦切换为 `direction = "counterclockwise"`，圆环切向随之反向，`"positive"` 与 `"negative"` 对应的物理 `in` 与 `out` 两侧也会同步互换。切换 `direction` 后务必预览复核成图。

## 对比 `"horizontal"`、`"parallel"` 与 `"perpendicular"` 三种刻度朝向 {#orientation}

在 `6 kb` 圆环上以千碱基格式（`scales::label_number(scale = 1e-3, suffix = " kb")`）并排对照三种文字旋转模式：

{{example:circular-axis-orientation}}

按刻度密度挑出最清爽的旋转方式：

1. **`"horizontal"`（左图）：** 让每个数字保持水平直立（`1.5 kb`、`3 kb`、`4.5 kb`），无需歪头——稀疏质粒刻度（`4–6` 个主断点）的首选。
2. **`"parallel"`（中图）：** 让数字紧贴圆环切线排列（下半圈自动翻转保持正读），既不扎进环内车道也不蹭到环外标签——最适合带 `8–16` 个刻度的密集微生物染色体！
3. **`"perpendicular"`（右图）：** 像钟表指针一样沿半径向外/向内辐射，适合简短数字（`1`、`2`、`3`）；较长字符串（如 `4.5 kb`）会占去较多径向宽度。

## 环形骨架与坐标轴控制参数速查表 {#axis-table}

| 控制参数 | 所属函数 | 有效值 / 单位 | 视觉效果 |
| --- | --- | --- | --- |
| `shape` | `geom_seq()` | `"line"`、`"band"`、`"double"` | 设定 `360°` 骨架轮廓 |
| `thickness` | `geom_seq()` | 数值（`mm`） | 控制色带宽度或双链间距 |
| `marker_count` | `geom_seq_arrow()` | 正整数（如 `4`） | 沿圆环重复绘制方向箭头 |
| `side` | `guide_seq_axis()` | `"positive"` / `"negative"` | 选择圆环外侧或内侧放置刻度 |
| `orientation` | `guide_seq_axis()` | `"horizontal"`、`"parallel"`、`"perpendicular"` | 设定刻度文字相对切线的旋转角度 |
| `theme` | `guide_seq_axis()` | `axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text`、`axis.title` | 局部定制环轴外观 |

## 优雅格式化 `kb` / `Mb` 刻度并读懂接缝标注 {#breaks-tips}

对于常见质粒（`2–15 kb`），搭配 `scales::label_comma()` 与 `4–6` 个均匀断点（如 `c(1, 1000, 2000, ...)`）即可清晰报告精确坐标。遇到细菌染色体（`1–6 Mb`）时，请切换为 `scales::label_number(scale = 1e-6, suffix = " Mb")` 缩短字符宽度，避免底部圆弧挤字。同时留意 `ggchord` 在 12 点钟闭合接缝处会自动标出 **`1 / L`**（例如 `pUC19` 上的 `1 / 2686`），让读者一眼核实起点碱基与质粒总长！

## 常见骨架与刻度报错排查 {#axis-troubleshoot}

- **报错 `side must be one of positive, negative`：** 把 `guide_seq_axis()` 中的 `"outside"`/`"inside"` 替换为 **`"positive"`** 或 **`"negative"`**。
- **`guide_seq_axis(theme = ...)` 报不支持的元素名：** 仅允许标准 ggplot2 轴元素（`axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text`、`axis.title`），切勿写 `ggchord.axis.*`。
- **双链环线在缩略图里糊成一条粗线：** 将 `geom_seq(shape = "double")` 的 `thickness` 提至 **`2.4–2.8 mm`**（`8–10 in` 整页矢量图则取 `1.4–1.8 mm`）。
- **刻度数字压住环内基因箭头：** 切换至 `guide_seq_axis(side = "positive")`（顺时针环的外侧），或适当调大 `position_lanes()` 的 `clearance`。
- **12 点钟接缝刻度 `1 / L` 与启动子标签碰撞：** 将 `start_angle` 轻轻旋偏（`-10°` 至 `15°`），或在 `breaks` 中略去紧挨 `1` 的冗余内部刻度。

## 让双链轨道 `shape = "double"` 与环内车道、环外刻度和谐共处 {#double-lane-harmony}

经典分子生物学期刊最偏爱**双链质粒轨道**（`geom_seq(shape = "double", thickness = 1.4–1.6)`）。当双链环同时夹着内侧基因车道与外侧刻度时，请核对两处细腻净距：将 `position_lanes(clearance = 2.0)` 留足，确保最外道环内箭头与内层 DNA 链之间保有清爽白边；刻度则选用 `guide_seq_axis(side = "positive")`（顺时针环的外侧）或克制的短刻度线，使刻度干脆地自*外层*链伸出而不扎穿双链之间的白色空腔！

## 从 `1 kb` 扩增子到 `5 Mb` 染色体的刻度密度速查 {#tick-density}

刻度太多会把圆环挤成繁杂的腕表表盘，太少又让人难定位基因坐标。按分子真实长度套用下面的实用断点表：

| 分子长度 | 推荐断点间距 | 清爽格式化器 | 推荐朝向 |
| --- | :---: | --- | --- |
| `<= 1.5 kb`（扩增子 / 合成微环） | 每 `200–250 bp` | `scales::label_comma()` | `"horizontal"` |
| `2–15 kb`（克隆与表达质粒） | `4–8` 个主断点（`500`–`2000 bp`） | `label_comma()` 或 `" kb"` | `"horizontal"` / `"parallel"` |
| `20–150 kb`（大噬菌体、BAC、叶绿体） | `6–10` 个主断点（`5–20 kb`） | `label_number(scale = 1e-3, suffix = " kb")` | `"parallel"` |
| `1–6 Mb`（细菌染色体） | `6–12` 个主断点（`0.5–1 Mb`） | `label_number(scale = 1e-6, suffix = " Mb")` | `"parallel"` |

## 教学场景为何推荐 `geom_seq_arrow()` 而非纯圆环 {#replication-cues}

在讲解细菌双向复制（`oriC → ter`）或质粒滚环复制时，加上 **`geom_seq_arrow(marker_count = 4, colour = "#B54F39")`** 会在圆周每 `90°` 重复提示一次方向极性，观众无需反复回头寻找 12 点钟的 `1 / L` 接缝就能一眼判断顺逆时针递增方向！

## 在深色演示主题中精准提亮环轴刻度 {#dark-ring-axes}

切换为 `theme_ggchord_dark()` 制作学术大会报告时，默认深灰刻度会瞬间隐身在炭黑背景里。只需在 `guide_seq_axis(theme = theme(axis.line = element_line(colour = "grey75"), axis.ticks = element_line(colour = "grey75"), axis.text = element_text(colour = "grey85")))` 中局部提亮，既锐利醒目又不干扰其他图层。切记：**`guide_seq_axis(theme = ...)` 仅接受这五项标准 ggplot2 轴元素**（`axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text`、`axis.title`），绝不可写 `ggchord.axis.*`。

## 将实心环带 `"band"` 与环内 CDS 箭头干净搭配 {#band-plus-cds}

当使用 **`geom_seq(shape = "band", thickness = 3.2, colour = "grey25")`** 把质粒复制子或物种类别直接编进环身，同时在环内排布 `geom_feature()` 箭头时，请守住两条简单护栏：把 `position_lanes(clearance = 2.6)` 适当调高，使环内箭头与宽厚的 `3.2 mm` 环身之间留出清爽白边；并将环带填充色调压柔和（如 `alpha = 0.85`），让环内鲜明的启动子与抗性基因箭头稳坐视觉主角！此外，只要 `geom_seq()` 与 `geom_feature()` 两层同时映射了 `fill`，务必各自用 `scale_for(..., layers = ...)` 彻底隔离两份离散图例。

## 重点巡检 `3` 点、`6` 点与 `9` 点钟位置的横向刻度余量 {#compass-ticks}

在 `orientation = "horizontal"` 模式下，**3 点与 9 点钟位置的刻度文字**横向伸出最远，最容易蹭到外圈水平折线标注；而 **12 点与 6 点钟**则相对紧凑。一旦某张质粒图左右两翼挤满了酶名或引物标签，立刻切换到 `guide_seq_axis(orientation = "parallel")`，3 点与 9 点的数字便会乖巧贴合在轨道边缘，瞬间在左右两侧各腾出好几毫米宝贵空白！

## 在不同量级环状分子上复核 12 点钟接缝刻度 {#seam-format}

记住 `ggchord` 会在 12 点钟闭合接缝处清晰印出 **`1 / L`**（如 `pUC19` 的 `1 / 2686` 或 `pETDuet-1` 的 `1 / 5420`）。遇到长达数兆碱基的细菌染色体（如 `4,641,652 bp`）时，换用 `labels = scales::label_number(scale = 1e-6, suffix = " Mb")` 能大幅压缩接缝文字宽度，防止长串千分位数字碰上附近的 `oriC` 标注。每次调整 `labels` 或 `direction` 后都别忘了直接放大看一眼 12 点接缝！

## `guide_seq_axis()` 如何处理圆环接缝处的 `check.overlap` 与 `gap` {#seam-overlap}

在环状质粒上，终点坐标 `L` 与起点坐标 `1` 紧挨在一起，最大与最小数值刻度天然容易发生重叠。`guide_seq_axis()` 默认开启 `check.overlap = TRUE`，正是为了让相互撞车的刻度数字自动隐去多余项，避免叠成一团难以辨认的黑块。如果读者需要同时看到起始位点 `1` 与质粒总长度，可以适当增大 `gap` 把刻度文字外推一些，或在圆环中心放置简洁的总标题，让接缝处只保留一个清爽的边界刻度。除非已经拉大刻度间距并逐字检查过最终导出矢量图，否则不建议在小型质粒上关闭 `check.overlap = FALSE`。

## 协调 `theme_ggchord_plasmid()` 与 `guide_seq_axis(theme = ...)` 局部轴样式 {#axis-theme-layering}

保持清晰的视觉层次，应当让全局主题负责字体家族与背景色，而把 `guide_seq_axis(theme = theme(...))` 严格限定在真正归属圆环坐标轴的五个元素上：`axis.line`、`axis.ticks`、`axis.ticks.length`、`axis.text` 与 `axis.title`。在局部轴主题里混入无关的面板或图例元素会被忽略或报错，这能避免圆环轴线与整幅图框的样式互相串扰。实践中建议给刻度短线选用偏浅的中性灰，给刻度数字选用略深的炭灰或黑色，让细密的径向刻度安静地起到定位作用，而不与彩色的 CDS 箭头抢夺注意力。

## 在紧凑细菌质粒上核验 `orientation = "parallel"` 刻度方向 {#parallel-validation}

切向排列的 `"parallel"` 刻度文字紧贴圆弧走势，能显著压缩窄幅多环布局或小型插图的径向占用空间。不过在圆环下半部分，绘制器会自动翻转文字朝向，确保读者不必歪头倒着读数字。只要把小于 `5 kb` 的质粒从 `"horizontal"` 切换到 `"parallel"`，就应重点复查 `3` 点和 `9` 点钟附近的刻度：如果 `gap` 保持为零，像 `12,500 bp` 这样带千位分隔符的长标签容易紧蹭骨架；改用简短的 `kb` 刻度或略微增大 `gap`，就能立刻恢复舒适的视觉呼吸感。
