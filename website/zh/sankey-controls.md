连接流带承载着每张桑基双列图的核心有向证据。除了默认平滑弧带之外，`ggchord` 还为 `coord_sankey()` 配齐了五项高杠杆走廊工具：**横排与命中聚合（`bundle_ggchord_links()`）**、**`route = "curve"` 与 `"straight"` 路由**、**端点渐变与箭尖**、**平滑避让（`avoid = "smooth"`）**，以及**单碱基连线（`geom_link_line()`）**。合理组合它们，能让密集的比对图始终清晰锐利、流向明确。

## 水平双排、命中聚合与方向箭尖 {#horizontal-and-tips}

设置 `coord_sankey(axis = "x")` 后，查询排位于上方、目标排位于下方。面对动辄数十条相邻碎片的密集 BLAST 输出，绘图前先调用 **`bundle_ggchord_links()`** 可把邻近共线命中汇总成带有 `n_members` 计数的清爽走廊，再配以 `geom_link_ribbon(tip = "to")` 在每条流带末端盖上指向目标的清晰箭头：

{{example:sankey-horizontal-tips}}

把握聚合前的三条实用要点：

- **`bundle_ggchord_links()` 保留完整源审计性：** 它在不改动 `genome_comparison_example$links` 的前提下生成汇总走廊，并把真实合并条数存入 `n_members` 供 `fill` 透明映射。
- **用 `min_bundle = 2` 过滤孤立噪声：** 仅将至少包含两条邻近共线 HSP 的区段聚合成汇总流带；调节 `bins = 12` 可灵活控制聚合的空间粒度。
- **方向箭尖一眼交代自上而下流向：** 哪怕在没有文字说明谁是查询、谁是目标的宽幅横排插图上，`tip = "to"` 也能让读者瞬间看清流向。

## 对比平滑 S 形弧带与直线斜带 {#routes}

两条在窄走廊内交叉的流带（`A 18–40` → `B 48–70` 与 `A 56–78` → `B 16–38`）在 **`route = "curve"`** 与 **`route = "straight"`** 下呈现出截然不同的视觉气质。并排对比两者：

{{example:sankey-ribbon-routes}}

仔细比较两种路由的可读性：

- **`route = "curve"`（左图）：** 水平切线手柄让流带进出两端严格垂直于双列骨架，勾勒出经典的平滑桑基 S 曲线，从头到尾宽度视觉感匀称流畅。
- **`route = "straight"`（右图）：** 直接以锐利多边形连起两端角点，毫无贝塞尔弯曲——在极其稀疏的小表或极简网络图里偶尔更显干脆，但遇到粗壮交叉流带时斜角切割会显得生硬刺眼。

牢记 `R/coord-sankey.R` 强制执行的路由边界：**`coord_sankey()` 仅支持 `route = "curve"` 与 `route = "straight"`，不支持 `route = "shared"`**（调用 `route = "shared"` 会明确报错并提示改回 `route = "curve"`）。

## 用端点渐变色与尖端箭头强化方向表达 {#gradient-tips}

当你想突出从查询参考（`Source`）流向目标基因组（`Target`）的方向感、而暂不映射 `identity_pct` 等连续指标时，可将 **`fill_mode = "endpoint"`**（`fill_from` → `fill_to`）与 **`tip = "to"`**、`tip_length = 3.2` 组合使用：

{{example:sankey-gradient-tips}}

遵守两条克制准则让端点渐变耐看而不花哨：选用沉稳的双色过渡（如灰蓝 `#2A6B8F` → 赤陶橙 `#C97C4B`），并将 `tip_length` 保持在 `2.5–4.0 mm` 的适中范围，以免过长箭尖扭曲视觉匹配宽度。因为 `fill_mode = "endpoint"` 直接在 `fill_from` 与 `fill_to` 之间插值，请避免在同一流带层再叠加 `aes(fill = identity_pct)`。

## 用 `avoid = "smooth"` 绕开骨架上的 CDS 箭头 {#avoid}

当宽幅同源流带从带有编码基因箭头的同一侧离开骨架时，默认渲染（`avoid = "none"`）会直接盖在红色 CDS 箭头上，冲淡颜色并模糊箭尖。开启 **`avoid = "smooth"`** 后，流带会自动沿着基因轮廓雕出一道平滑的白色避让领口：

{{example:sankey-ribbon-avoid}}

仔细对比左右两幅图的序列 **A**：左图（`avoid = "none"`）中青绿流带直接糊在红色正链箭头上，将其染暗成棕褐色；右图（`avoid = "smooth"`）则优雅地退让开避让凹槽，同时把标尺上的真实接触范围（`15..70`）完整交代清楚！同时记得把 `geom_link_ribbon()` 放在 `geom_seq_arrow()` 与 `geom_gene()` *之前*，确保锐利的深色骨架与基因外框始终浮在最上层。

## 用 `geom_link_line()` 连接精确单碱基位点 {#point-links}

流带用于表达同源区间（`start..end`），而**催化残基、SNP 位点对、基序锚点与重组断点**属于单坐标位点（`pos`、`pos2`）。此时应改用 **`geom_link_line()`** 搭配 `route = "curve"` 与封闭型 `grid::arrow()` 箭头：

{{example:sankey-point-links}}

核对点连接的规范列名：**务必映射 `seq_id` + `pos` 与 `seq_id2` + `pos2`**（切勿误传区间列 `start`/`end`）。留意图中两条 `A → B` 连线自左向右发出，而那条 `B → A` 基序箭头（`seq_id = "B", seq_id2 = "A"`）同样忠实依照显式查询/目标顺序绘出！

## 桑基图连接控制参数速查表 {#ribbon-table}

| 参数 | 所属函数 | 可选值 / 默认值 | 作用 |
| --- | --- | --- | --- |
| `route` | `geom_link_ribbon()`、`geom_link_line()` | `"curve"`（默认）、`"straight"` | 平滑 S 曲线 vs. 直线多边形（不支持 `"shared"`） |
| `avoid` | `geom_link_ribbon()` | `"none"`（默认）、`"smooth"` | 沿骨架 CDS 箭头雕出平滑白色避让凹槽 |
| `fill_mode`、`fill_from`、`fill_to` | `geom_link_ribbon()` | `"solid"`（默认）、`"endpoint"` | 查询端至目标端平滑色带渐变 |
| `tip`、`tip_length` | `geom_link_ribbon()` | `"none"`、`"to"`、`"from"`、`"both"` / `mm` | 在流带端部增加方向尖角 |
| `arrow` | `geom_link_line()` | `grid::arrow(...)` | 为有向单碱基连线添加箭头 |
| `bins`、`min_bundle` | `bundle_ggchord_links()` | 正整数 | 控制聚合空间粒度与最小合并条数 |

## 桑基流带与单点连线排查 {#ribbon-troubleshoot}

- **报错 `coord_sankey(): route = 'shared' is unsupported`：** 请改回 `route = "curve"`（可搭配 `avoid = "smooth"`）。
- **半透明流带盖住红/蓝 CDS 箭头：** 开启 `avoid = "smooth"`，并在 `+` 链中把 `geom_gene()` 放到 `geom_link_ribbon()` *之后*。
- **`geom_link_line()` 画不出任何连线：** 检查 `aes()` 是否映射了 `pos` 与 `pos2`，而不是区间列 `start`/`end`/`start2`/`end2`。
- **粗壮的 `route = "straight"` 流带交叉处显得生硬拥挤：** 换回 `route = "curve"`，将 `alpha` 降至 `0.42–0.52` 并配 `0.25–0.30 mm` 细描边（如 `case-sankey.R`）。

## 分层绘制相邻连接与跨行连接（旗舰级进阶技巧） {#layering-links}

四基因组旗舰脚本（`case-sankey.R`）里最值得借鉴的一招，是**把同一张连接表拆成两个独立的 `geom_link_ribbon()` 图层叠加**：底层画密集的**相邻行**流带（`alpha = 0.50`，清爽无重框），上层画远距的**跨行**流带（`alpha = 0.33`，辅以柔和 `#547568`、`linewidth = 0.28` 细边框）。由于两层共享同一套 `scale_fill_identity_pct()` 配色标度，**每条流带依然忠实报告真实一致性数值**，而读者却能一眼把局部共线块和远距跨行跳跃区分得清清楚楚！

## 何时使用 `bundle_ggchord_links()`，何时保留原始未聚合 HSP {#bundle-decision}

**`bundle_ggchord_links()`** 最适合用于**高密度宏观概览图**——当数十甚至上百条碎小的 BLAST 片段叠成一团时，聚合能让主干走廊与成员计数（`n_members`）重新浮出水面。但如果整张图核心 HSP 少于 `15–20` 条，或者你的论文正要讨论某个具体的重组断点、缺失缺口或微型倒位，请直接绘制**未聚合的原始命中**，以免细小缺口或反转片段在视觉上被平滑抹掉。凡启用聚合，务必在图注中写清 `bins` 与 `min_bundle` 参数值！

## 检查 `geom_link_line()` 的箭头比例与视觉属性归属 {#line-arrow-tips}

因为 `geom_link_line()` 绘制的是一维曲线而非实心多边形，它只响应 **`colour` 与 `linewidth`**（绝不响应 `fill`）。为其添加封闭型箭头（`grid::arrow(length = grid::unit(2.4, "mm"), type = "closed")`）时，建议把 `linewidth` 控制在 `0.7–1.1` 之间，既与 `linewidth = 1.1` 的序列骨架协调呼应，又不会抢走两列 CDS 箭头的风头。

## 将端点渐变 `fill_mode = "endpoint"` 与 `alpha`、细边框妥帖搭配 {#endpoint-polish}

端点渐变色带（`fill_mode = "endpoint"`）在搭配**略高的透明度（`alpha = 0.68–0.78`）**与**极轻边框（或不描重框，仅取 `linewidth = 0.18` 细线）**时最为耐看，从查询端灰蓝到目标端赤陶橙的平滑过渡能自然引导视线横跨走廊。若画面中有超过 `6–8` 条渐变流带剧烈交叉叠压，记得把 `alpha` 回调到 `0.45–0.55`，让交汇处保持清透易辨而不发闷混浊。

## 科学准确地解读聚合流带上的 `n_members` 指标 {#bundle-interpretation}

只要用 `fill = n_members` 给聚合后的桑基流带着色，务必提醒自己和读者：**`n_members` 统计的是合并的比对片段条数，绝非核苷酸一致性百分比或演化分歧度**！一条合并了 `12` 段短小 `200 bp` 重复片段的走廊，`n_members` 会远高于一整块连续 `15 kb`、`99%` 一致的完美共线性区段！因此请务必把图例标题写清为 `"Merged hits (n)"`（或 `"Bundle size"`），并在图注中注明 `bins` 与 `min_bundle` 参数，确保读者准确理解颜色深浅的真实含义。

## 混排自身重复与跨基因组流带时的叠加次序 {#self-plus-cross}

当同一走廊里既有水平横跨的自身连接（`A → A`）又有多条斜穿的跨基因组流带（`A → B`）时，建议**先画较宽的斜跨连接，再叠加较短的水平自身连接**（并微调 `alpha`）。这种先后次序能让青绿或紫色的自身重复带清晰浮在跨基因组大弧带之上，两侧骨架上的真实接触刻度也能全程保持一目了然。

另外请留意，在横排 `coord_sankey(axis = "x")` 模式下，`tip = "to"` 会自动竖直朝下指向目标排——即便完全省去额外轴标题或文字图例，读者依然能瞬间辨明流动方向与查询/目标主次关系。
