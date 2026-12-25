连接连带承载着任何一张辐条图的核心科学故事。与水平的 `coord_collinear()` 不同——那里只需用竖直带子连接平行的横行——`coord_spokes()` 必须让连带穿越从紧凑 `45°` 相邻扇区到直跨 `180°` 正对辐条的各种夹角。熟练掌握 **`avoid = "smooth"`**、**`route = "curve"` 与 `"straight"`**、**端点渐变与指向箭头**，以及**单点连接 `geom_link_line()`**，才能确保每一条同源关系都清晰锐利且几何诚实。

## 用 `avoid = "smooth"` 沿辐条特征雕出平滑避让凹槽 {#avoid}

当宽幅连带贴近一条同一侧同时画有 CDS 箭头的辐条时，默认模式（`avoid = "none"`）会把半透明色带直接盖在基因箭头身上，冲淡链色并模糊基因边界。切换为 **`geom_link_ribbon(..., avoid = "smooth")`** 后会自动检测与辐条注释的重叠位置，并沿着基因轮廓平滑雕琢出一道干净的白色避让凹槽：

{{example:spokes-ribbon-avoid}}

仔细对比左右两幅图中辐条 **B**（`pos 32–48`）位置的差异：

- **左图（`avoid = "none"`）：** 青绿色同源连带直接涂抹在红色正链 CDS 箭头上，把鲜红染成暗沉的棕褐色，箭尖也融进了连带边界里。
- **右图（`avoid = "smooth"`）：** 连带边界沿弧形领口平滑退让在红色 CDS 箭头外侧，标尺上的完整同源跨度（`15..70`）与鲜艳的红色编码基因同时清晰可见、互不抢戏。

还要牢记一个图层顺序习惯：**配合 `avoid = "smooth"` 时依然要注意绘制先后顺序**。把 `geom_link_ribbon()` 写在 `geom_seq_arrow()` 与 `geom_gene()` 之前，就能确保哪怕 `alpha` 较高，深色骨架描边与清晰的基因轮廓线也始终浮在连带上方。此外，`avoid_strength`（默认 `0.5`）用于调节避让领口远离障碍物的宽裕幅度；在不太拥挤的三辐星图上，默认值 `0.5` 直接就能给出教科书级的利落轮廓。

## 为什么正对辐条必须使用 `route = "curve"` {#routes}

在 `coord_spokes()` 上最容易让新手吃惊的几何失效，发生在连接两条相隔 **`180°` 正对** 的辐条时（例如对称十字四辐星图里的 `S1 ↔ S3` 与 `S2 ↔ S4`）。下面在同一组四辐星图上并排对比 **`route = "curve"`**、**`route = "straight"`** 与 **`route = "curve", avoid = "smooth"`**：

{{example:spokes-ribbon-routes}}

直接盯住**中间图**（`route = "straight"`）——几乎每位初学者都会在这里踩一次坑：

- **左图（`route = "curve"`）：** 两组正对辐条（`S1 ↔ S3` 与 `S2 ↔ S4`）都顺畅地沿圆弧绕过中心轮毂，从一端到另一端完整保留 `30 bp` 的真实宽度。
- **中图（`route = "straight"`）：** 因为 `S1` 与 `S3` 恰好共线穿过圆心，连接 `S1 25–55` 与 `S3 25–55` 的直线连带在平面上**彻底侧扁坍缩成了一条细如发丝的虚线**！尽管输入数据完全正确，整条同源带却几乎肉眼隐形。
- **右图（`avoid = "smooth"`）：** 把 `route = "curve"` 与 `avoid = "smooth"` 结合起来，既能保持每组正对连带的完整带宽，又能在途中平滑绕过障碍与辐条特征。（另请注意：本示例故意只给了较小的 `offset_along = 5`，因此 `S2` 与 `S3` 裸标签落进了外拱弧带内部；正式出图时只需调大 `offset_along` 或改做侧向偏置即可避开。）

顺带记牢一条坐标系边界：**`coord_spokes()` 只支持 `route = "curve"` 与 `route = "straight"`——不支持 `route = "shared"`**（后者属于 `coord_chord()` 与多环路由）。如果在辐条图上误传 `route = "shared"`，程序会主动报错并提示改回 `route = "curve"`。

## 用端点渐变色与箭头尖端表达方向性 {#gradient-tips}

当你想把一条**查询参考（`Source`）**对比到多个下游目标（`Target_1`、`Target_2`）时，纯色连带只能看出区间配对，却看不出哪一端是出发点。把 **`fill_mode = "endpoint"`**（`fill_from` → `fill_to`）与 **`tip = "to"`**、`tip_length = 3.0` 组合使用，就能让每条连带化作从 `Source` 流向目标的渐变方向箭带：

{{example:spokes-ribbon-gradient-tips}}

三条克制的配色与比例细节让端点渐变保持高级而不花哨：

1. **克制的双色过渡：** 从 `Source` 端的灰蓝色（`#2A6B8F`）柔和过渡到目标端的赤陶橙（`#C97C4B`），方向线索一眼可辨，又避免了刺眼的彩虹色噪声。
2. **适中的箭尖长度：** `tip_length = 3.0`（`mm`）刚好勾勒出利落的落点箭头而不吞噬刻度接触面；在短连带上使用过长（`> 8 mm`）的箭尖反而会扭曲视觉匹配宽度。
3. **固定渐变 `fill_mode = "endpoint"` 不与数据映射混用：** 因为 `fill_mode = "endpoint"` 在 `fill_from` 与 `fill_to` 之间直接插值，请避免在同一图层再映射 `aes(fill = identity_pct)`——二选一即可保持图例语义清晰无歧义。

## 用 `geom_link_line()` 连接精确单碱基位点 {#point-links}

连带擅长表达同源区间（`start`..`end`），但催化残基、SNP 位点对、重组断点或保守基序锚点都属于**单坐标位点（`pos`、`pos2`）**。此时应改用 **`geom_link_line()`** 配合 `route = "curve"` 与可选的 `grid::arrow()` 箭头，按 `pair_type` 着色精准串联每对位点：

{{example:spokes-point-links}}

核对点连接的规范列名：**画单点锚定切勿给 `geom_link_line()` 传 `start`/`end`**——第一端必须映射 **`seq_id` + `pos`**，第二端必须映射 **`seq_id2` + `pos2`**。同样地，保留 `route = "curve"` 可以保证哪怕连接 `180°` 正对辐条的单点箭头，也会优雅地绕过中心轮毂弯曲前行，而不是笔直扎穿圆心轴线。

## 辐条图连接层参数完整速查表 {#ribbon-table}

| 参数 | 所属函数 | 关键取值 / 默认值 | 在 `coord_spokes()` 上的作用 |
| --- | --- | --- | --- |
| `route` | `geom_link_ribbon()`、`geom_link_line()` | `"curve"`（默认）、`"straight"` | 正对 `180°` 辐条必须选用 `"curve"` |
| `avoid` | `geom_link_ribbon()` | `"none"`（默认）、`"smooth"` | 沿辐条特征雕出平滑白色避让凹槽 |
| `avoid_strength` | `geom_link_ribbon()` | 数值标量（默认 `0.5`） | 调节避让领口远离障碍物的幅度 |
| `fill_mode`、`fill_from`、`fill_to` | `geom_link_ribbon()` | `"solid"`（默认）、`"endpoint"` | 从起点端向终点端平滑渐变着色 |
| `tip`、`tip_length` | `geom_link_ribbon()` | `"none"`（默认）、`"to"`、`"from"`、`"both"` / `mm` | 在连带轮廓端部增加指向尖角 |
| `gap` | `geom_link_ribbon()` | 数值 `mm`（默认 `0.4`） | 与骨架轴线保留精致微缝 |
| `arrow` | `geom_link_line()` | `grid::arrow(...)` | 为有向单碱基连线添加箭头 |

## 隐形、遮挡与报错连带的快速排查 {#ribbon-troubleshoot}

- **连接正对辐条的连带消失成一条细线：** 将 `route = "straight"` 改为 **`route = "curve"`**；共线 `180°` 辐条会把直线连带彻底压扁成侧边线。
- **报错提示 `route = 'shared' is unsupported`：** `coord_spokes()` 仅支持 `"curve"` 与 `"straight"`，请改回 `"curve"`（可搭配 `avoid = "smooth"`）。
- **半透明连带盖住辐条上的红/蓝 CDS 箭头：** 在 `geom_link_ribbon()` 上开启 `avoid = "smooth"`，并确保 `geom_gene()` 图层写在连带图层*之后*。
- **改用 `geom_link_line()` 后什么线都没画出来：** 检查 `aes()` 是否映射了单碱基列 `pos` 与 `pos2`，而不是区间列 `start`/`end`/`start2`/`end2`。

## 密集星图中微调连带弧度、透明度与描边粗细 {#ribbon-polish}

当一张四至六辐比较图的同源连带超过 `10–15` 条时，决定画面是“层次分明”还是“糊成一团”的关键，往往就在三个极克制的样式细节里：

1. **适中的填充透明度（`alpha = 0.42–0.52`）：** 把 `alpha` 控制在 `0.55` 以下，即使亮黄色的 `98%` 高保守带压过青绿色的 `82%` 远缘带，底层较弱的同源区间依然隐约可辨，绝不会被彻底埋没。
2. **纤细且低对比的边框描线（`linewidth = 0.25–0.32`，柔和 `#3F695D` 或 `grey40`）：** 哪怕两条重叠连带的填充色十分接近，清晰的细描边也能让各自的精确起止边界（`start`、`end`）毫不含糊地交代出来。
3. **协调的 `bulge` 与 `curvature` 弧线参数：** 四基因组旗舰案例（`case-radial.R`）采用 `curvature = 0.86`、`bulge = 0.20`，让相邻扇区外弧恰到好处地向外舒展，从而让 `across` 连带与 `neighbour` 扇区清晰错层。微调 `bulge` 时建议保持在 `0.10–0.25` 之间——过大容易把连带弧顶甩到外端序列名身上。

## 在 `coord_spokes()` 上诚实保留链向证据 {#strand-honesty}

凡是基于真实基因组比对绘制连带，请始终把 `read_blast()` 输出的 `strand` 与 `strand2`（或显式相对 `direction`）原封不动映射进 `geom_link_ribbon()`。保留真实链列不仅能把方向证据完整传递给底层对象，还能让 `suggest_sequence_layout()` 准确识别需要翻设为 `-1` 的倒位病毒基因组；并且日后一旦你决定把同一段绘图代码从 `coord_spokes()` 一键换成 `coord_collinear()` 或 `coord_chord()`，全部链向逻辑都无需重写就能无缝生效。请牢记科学诚实底线：**绝不要为了省事把缺失链向伪造填成 `strand2 = "+"`**——确实无链信息时保留 `"."`，让读者与诊断工具都能清晰区分“已知极性”与“未知方向”。

## 用虚实边框直观区分 `neighbour` 与 `across` {#route-encoding}

当对称星图里同时存在相邻辐条间的连接（索引距离为 `1`，或首尾回环的 `N - 1`）与跳过中间辐条的远程连接（距离 `>= 2`）时，非常值得借鉴 `case-radial.R` 的经典编码技巧：**根据辐条排序索引派生 `route_class` 并映射至 `linetype`（实线 `solid` 对虚线 `dashed`）**，同时把 `fill` 专职留给核苷酸一致性。这样双通道并举，读者绝不会把一条虚线跨越辐条的远距匹配误判成途中经过的某根辐条上的局部命中。
