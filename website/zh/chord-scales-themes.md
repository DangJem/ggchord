复杂的科研弦图经常需要在同一画面里编码三到四个不同的变量：连带填色表示连续的一致性百分比，基因填色表示离散的正负链（`+` / `-`），骨架线条表示参考序列归属，外圈定量轨带表示数值深度。在标准 `ggplot2` 中，两个同样映射了 `fill` 的图层被迫共用*同一套*填色标度——一旦一边是连续数值（`0..100`）、另一边是离散分类（`"+"`, `"-"`），立刻就会冲突报错。

`ggchord` 无需发明 `fill_gene` 或 `fill_link` 这类冗余美学名：你依然照常在 `aes()` 中写 `fill`、`colour` 和 `y`，只需给目标图层或轨带命名 **`id`**，再用 **`scale_for()`** 将普通 `ggplot2` 标度精准绑定到指定目标即可。

## 用 `scale_for()` 隔离连带填色、基因填色与轨带 Y 轴 {#scoped-scales}

下例同时在同一张弦图上共存了三套本应冲突的映射：

- **`hits`** 将连续变量 `identity_pct` 映射到 `fill` → `scale_for(scale_fill_identity_pct(...), layers = "hits")`。
- **`genes`** 将离散变量 `strand` 映射到 `fill` → `scale_for(scale_fill_strand(...), layers = "genes")`。
- **`depth`** 将定量列 `val` 映射到轨带 `y` → `scale_for(scale_y_continuous(...), tracks = "depth")`。

{{example:chord-scoped-scales}}

核对成图周围的图例与坐标轴：**Identity (%)**、**Strand** 与 **Depth** 各自独立训练、互不干扰，也没有任何标度冲突提示。

组合图层时只需记住一条实用原则：`scale_for()` 在添加到图形的那一刻就会锁定目标。显式写清 `layers = "hits"` 或 `tracks = "depth"`，即使日后调整图层顺序或封装成复用绘图函数，标度目标依然稳固可靠。此外，两套局部标度如果试图同时接管同一图层的同一视觉通道，`ggchord` 会立刻报错，避免其中一套被静默覆盖。

## 对比阶梯式与连续式一致性色条 {#identity-guides}

BLAST 与 PAF 比对给出的一致性百分比范围为 `0` 到 `100%`，但大多数同源区块都集中在 `80%`–`100%` 之间。普通的均匀线性渐变会把将近五分之四的色域浪费在 `0..80%` 上，反而让 `90%`、`95%` 和 `100%` 挤得难以肉眼分辨。

**`scale_fill_identity_pct()`** 针对这一特点内建了 `0, 50, 80, 90, 95, 100` 的关键断点与比例色条：

{{example:chord-identity-guides}}

- **`binned = TRUE`**（默认，**左图**）：按离散区间（`0, 50, 80, 90, 95, 100`）分段着色，一眼就能辨别某条连带是高于 `95%` 还是落在 `80–90%` 之间。
- **`binned = FALSE`**（**右图**）：呈现平滑连续渐变，同时依然按生物学断点在色条上清晰标注刻度。

将 `scale_fill_identity_pct()` 搭配对称的 `scale_colour_identity_pct()` 使用（当把一致性映射到点连接或描边线条而不是面状填色时）。

## 用 `show.legend` 清理多余图例键 {#legend-clean}

按 `ggplot2` 默认规则，只要某个图层映射了某项美学，它就会向对应图例中绘制自己的图符。当连带层同时映射 `fill = identity_pct` 和 `colour = seq_id`（给连带边框染上源序列颜色）时，它的宽矩形色块也会顺带混进 **Sequence** 颜色图例中。

向 `show.legend` 传入**命名逻辑向量**即可逐通道精准开关图例参与：

{{example:chord-legend-clean}}

对照两幅图：**右图**在 `geom_link_ribbon()` 上设置 `show.legend = c(fill = TRUE, colour = FALSE)`，完整保留了 **Identity (%)** 色条，同时让 **Sequence** 图例只干净显示骨架线条。面对同时映射多项美学的 `geom_gene()` 或 `geom_seq_arrow()`，都可以如法炮制。

## `scale_for()` 与全局标度、默认预设的优先级规则 {#scale-precedence}

在 `ggchord` 中，所有标度严格遵循四级优先级，确保你的显式声明永远优先生效，又绝不会意外破坏无关图层：

1. **用户局部标度（`scale_for(..., layers = ..., tracks = ...)`）：** 对指定目标图层或轨带拥有最高优先级；在添加到图形时立即锁定目标，后续调整图层顺序也不会漂移绑定。
2. **用户全局标度（普通的 `scale_fill_*()`、`scale_colour_*()` 等）：** 作用于所有未被局部 `scale_for()` 认领的图层。
3. **领域预设标度（例如为 `geom_gene()` 自动启用的 `scale_fill_strand()` 默认）：** 当用户未显式声明标度时，提供符合生物学直觉的合理默认值。
4. **`ggplot2` 通用推断标度：** 仅当上述三层均未覆盖时兜底生效。

### 弦图常用内建生物学标度速查

| 函数 | 主要美学 | 核心用途与默认行为 |
| --- | --- | --- |
| `scale_fill_identity_pct()` | `fill` | 针对连带优化的 `0/50/80/90/95/100%` 色条（支持 `binned = TRUE/FALSE`） |
| `scale_colour_identity_pct()` | `colour` | 适用于 `geom_link_line()` 或连带描边的一致性配色 |
| `scale_fill_strand()` | `fill` | 清晰区分 `+` / `-` / `.` 的基因链向填色 |
| `scale_colour_strand()` | `colour` | 适用于描边或引物线的链向颜色标度 |
| `scale_colour_sequence()` | `colour` | 面向 `seq_id` 分类区分的高对比离散配色 |
| `scale_fill_sequence()` | `fill` | 适用于 `"band"` 实心骨架的序列分类填色 |
| `scale_seq_continuous()` | 局部序列轴 | 控制刻度位置、千分位/kb 标签及 `guide_seq_axis()` 导览 |

### 针对环形标尺的常用 `ggchord` 主题元素

微调内建主题（`theme_ggchord_minimal()`、`theme_ggchord_publication()` 或 `theme_ggchord_dark()`）时，请传入针对专用序列轴元素的 `ggplot2::theme()` 参数，而不是直角坐标的 `axis.text.x`：

| 主题元素 | 控制对象 | 常用调整示例 |
| --- | --- | --- |
| `ggchord.axis.line` | 圆弧坐标标尺主线 | `element_line(colour = "grey35", linewidth = 0.4)` |
| `ggchord.axis.ticks` | 圆弧主刻度短线 | `element_line(colour = "grey35", linewidth = 0.35)` |
| `ggchord.axis.text` | 刻度数字文字 | `element_text(size = 7.5, colour = "grey20")` |
| `ggchord.axis.text.offset` | 刻度线端到数字的物理间距 | `grid::unit(1.8, "mm")` |
| `legend.position` | 多图例组合位置 | 宽幅双栏用 `"right"`，窄高单栏用 `"bottom"` |

## 多图层弦图的色彩无障碍与图例精简法则 {#accessibility}

科研论文中的弦图经常需要同时经受彩屏展示、期刊黑白打印与色盲友好检验。坚持以下四条配色与图例习惯，成图在任何介质上都能清晰耐看：

1. **拉开不同图层的明度对比：** 用饱满深色绘制细小的 CDS 基因箭头，用柔和半透明色调绘制宽阔的圆内同源连带（`alpha = 0.40–0.50`）。即使把整页 PDF 转为灰度打印，高对比度的箭头与清晰的骨架边缘依然能从浅灰连带背景中利落跳出。
2. **在整篇论文的系列图中统一一致性色条：** 在主弦图、共线性条带图与点阵图之间共用同一套 `scale_fill_identity_pct()`（`0/50/80/90/95/100%`）断点色标，审稿人无需每看一幅新图就重新记忆一套颜色编码。
3. **删掉已经自明的冗余图例：** 只要每条序列骨架旁都已经挂上了清晰的 `geom_seq_label()` 编号，就果断加上 `scale_colour_sequence(guide = "none")`，把宝贵空间让给真正承载定量信息的 **Identity (%)** 色条与 **Strand** 图例。
4. **分清固定样式覆盖与映射冲突：** 记住 `ggplot2` 与 `ggchord` 的严格规则：在某图层上显式写死固定 `geom_gene(fill = "grey70")` 可以合法覆盖外层继承的 `fill` 映射；但如果把固定 `fill` 与局部 `aes(fill = ...)` 同时写在*同一个*图层上，系统会立刻报错，杜绝无意间遮蔽 `fill` 科学映射。

## 标度与主题常见排错 {#scale-troubleshooting}

- **两个图层意外共用了同一个填色图例：** 给两层分别赋予唯一的 `id`（如 `id = "hits"` 与 `id = "genes"`），并把其中一套填色标度包裹在 `scale_for(..., layers = "genes")` 内即可彻底隔离。
- **轨带纵轴刻度缺失或被截断：** 核对 `scale_for(scale_y_continuous(limits = ...), tracks = "depth")` 是否完整覆盖数据极值（以及 `geom_track_bar()` 的非零 `baseline`）。
- **修改 `theme()` 却不影响圆弧刻度：** 环形局部标尺受 `ggchord.axis.text` 与 `ggchord.axis.text.offset` 控制；Cartesian 的 `axis.text.x` 刻意不干涉局部序列坐标轴。

## 一键切换出版与演示主题 {#themes}

`ggchord` 内置了多套专为序列图形调优的主题——在不改动任何生物学坐标的前提下，统一优化画布背景、字体层级、轴刻度与图例间距：

- **`theme_ggchord_minimal()`**：通透浅色背景，适合探索性分析与补充材料。
- **`theme_ggchord_publication()`**：对比度克制、线条利落，配温和纸感底色，适合期刊 PDF 排版。
- **`theme_ggchord_dark()`**：深岩灰底色并自动提亮默认文字与导览线，适合学术报告幻灯片与海报。

在同一张双序列弦图上并排对比三套主题：

{{example:chord-themes-compare}}

如需进一步微调圆弧刻度字体或离骨间距，请在 `theme()` 中针对 `ggchord.axis.text`、`ggchord.axis.text.offset` 或 `ggchord.axis.line` 等专用元素设置，而非普通的 `axis.text.x`，这样改动才会一致应用到圆周上的每一条弧形标尺。同时，在为多图例出版图收尾时，建议顺手给 `theme_ggchord_publication()` 配上适度宽裕的 `plot.margin = margin(8, 8, 8, 8, unit = "mm")` 与 `legend.box.spacing = unit(4, "mm")`，能有效防止色条标题或最外侧换行基因名紧贴甚至擦过 PDF 裁切边界，在期刊排版缩放时始终保留舒适呼吸感。另外，如果同一幅核心图既要放进白底期刊 PDF 又要放进深色学术报告幻灯片，建议把公共骨架与几何层存为一个 `p_base` 对象，仅在导出前分别叠加 `+ theme_ggchord_publication()` 或 `+ theme_ggchord_dark()`——绝不要为了换配色把整段绘图代码复制成两份维护。
