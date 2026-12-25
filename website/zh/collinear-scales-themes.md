出版级共线性图经常需要在同一画面里编码三到四个独立变量：同源连带填色表示连续 `identity_pct`，编码箭头填色表示离散 `strand`（`+` / `-`），骨架线条表示序列归属，外置定量轨带表示数值深度。`ggchord` 既不强迫共用单一 `fill` 标度，也不发明冗余美学名——你依然照常在 `aes()` 中写 `fill`、`colour` 与 `y`，再用 **`scale_for()`** 精准隔离作用域即可。

## 用 `scale_for()` 隔离连带填色、基因填色与轨带 Y 轴 {#scoped-scales}

下例在同一张线性共线性图上和平共存三套本应冲突的标度：

- **`hits`** 将连续 `identity_pct` 映射到 `fill` → `scale_for(scale_fill_identity_pct(...), layers = "hits")`。
- **`genes`** 将离散 `strand` 映射到 `fill` → `scale_for(scale_fill_strand(...), layers = "genes")`。
- **`depth`** 将定量列 `val` 映射到轨带 `y` → `scale_for(scale_y_continuous(...), tracks = "depth")`。

{{example:collinear-scoped-scales}}

逐一检查三组图例与坐标轴：**Identity (%)**、**Strand** 与 **Depth** 严格各自训练、零串扰。由于 `scale_for()` 在添加到图形的那一刻即锁定目标，后续调整图层顺序也不会意外漂移绑定。

## 对比阶梯式与连续式一致性色条 {#identity-guides}

绝大多数有生物学意义的同源命中都集中在 `80%` 到 `100%` 之间。普通均匀渐变会把大部分色域浪费在 `0..80%` 噪声上。**`scale_fill_identity_pct()`** 内建了 `0, 50, 80, 90, 95, 100` 关键断点：

{{example:collinear-identity-guides}}

- **`binned = TRUE`**（默认，**左图**）：离散分段色阶让 `> 95%` 核心同源与 `80–90%` 匹配一眼可分。
- **`binned = FALSE`**（**右图**）：平滑连续渐变，同时保持相同的生物学断点间距。

## 用 `show.legend` 清除重复图例键 {#legend-clean}

当连带层同时映射 `fill = identity_pct` 与 `colour = seq_id` 时，`ggplot2` 会把宽矩形连带图符混入 **Sequence** 颜色图例。传入命名逻辑向量 `show.legend = c(fill = TRUE, colour = FALSE)` 即可精准移出多余图符，同时完整保留 **Identity (%)** 色条：

{{example:collinear-legend-clean}}

## 一键切换出版与演示主题 {#themes}

在完全相同的双行共线性图上并排对比三套内建 `ggchord` 主题：

{{example:collinear-themes-compare}}

- **`theme_ggchord_minimal()`**：通透浅色背景，适合分析笔记与补充材料。
- **`theme_ggchord_publication()`**：温和纸感底色与克制线宽，专为期刊 PDF 调优。
- **`theme_ggchord_dark()`**：高对比度深岩灰底色，适合报告幻灯片与海报。

## 常用内建生物学标度与无障碍配色准则 {#biological-scales}

在整篇论文的系列插图中统一使用 `ggchord` 内建的领域标度，能让审稿人无需每看一幅新图就重新记忆一套颜色编码：

| 函数 | 主要美学 | 核心用途与默认行为 |
| --- | --- | --- |
| `scale_fill_identity_pct()` | `fill` | 面向同源连带的 `0/50/80/90/95/100%` 断点色条（`binned = TRUE/FALSE`） |
| `scale_colour_identity_pct()` | `colour` | 适用于 `geom_link_line()` 或连带描边的一致性色标 |
| `scale_fill_strand()` | `fill` | 清晰区分 `+` / `-` / `.` 的 CDS 与特征填色 |
| `scale_colour_strand()` | `colour` | 适用于引物线条或描边的链向色标 |
| `scale_colour_sequence()` | `colour` | 面向 `seq_id` 的高对比色盲友好离散配色 |
| `scale_fill_sequence()` | `fill` | 适用于 `"band"` 实心骨架的序列分类填色 |
| `scale_seq_continuous()` | 局部序列轴 | 控制刻度位置、千分位/kb 格式化与 `placement = "shared"` / `"local"` |

以下四条无障碍与图例精简法则，能让多图层共线性图即使转为灰度打印依然层次分明：

1. **拉开不同图层的明度层级：** 用饱满深色画小巧的 CDS 箭头，用柔和半透明色画宽阔的行间连带（`alpha = 0.45–0.55`）。即使转成黑白稿，箭头、骨架与刻度依然利落跳出。
2. **果断隐藏已经自明的图例：** 只要左缘 `geom_seq_label()` 已经写清每行编号，就加上 `scale_colour_sequence(guide = "none")`，把宝贵横向宽度完整留给序列比对本身及真正有信息的 **Identity (%)**、**Strand** 与 **Depth** 图例。
3. **分清合法固定覆盖与映射冲突：** 传入 `geom_gene(fill = "grey70")` 可合法覆盖继承来的 `fill` 映射；但在同一图层里同时写死固定 `fill` 与局部 `aes(fill = ...)` 会立刻报错，彻底杜绝无意间遮蔽科学映射。
4. **用 `plot.margin` 保护右端刻度与色条标题：** 在 `theme_ggchord_publication()` 外顺手搭配 `plot.margin = margin(8, 10, 8, 8, unit = "mm")` 与 `legend.box.spacing = unit(4, "mm")`，防止右端全长刻度（`L`）或色条标题贴到 PDF 裁切边界。

## 标度冲突与主题覆写常见排错 {#scale-troubleshoot}

- **两个图层意外合并进同一个图例：** 为两层分别赋予唯一 `id`（如 `id = "hits"`、`id = "genes"`），并把其中一套标度包进 `scale_for(..., layers = "genes")`。
- **两套 `scale_for()` 同时认领同一图层的同一通道：** `ggchord` 会直接报错拒绝静默覆盖——核对 `layers` 与 `tracks` 选择器即可定位冲突。
- **轨带柱形在基线或顶部被裁断：** 检查 `scale_for(scale_y_continuous(limits = ...), tracks = "<id>")` 是否完整覆盖数据极值与自定义 `baseline`。
- **修改 `axis.text.x` 却不影响序列行刻度：** 线性序列标尺专门受 `ggchord.axis.*` 主题元素控制，避免与常规直角坐标轴互相干扰。

## 标度优先级与 `ggchord` 专用主题元素 {#scale-precedence}

`ggchord` 严格遵循四级标度解析优先级：

1. **用户局部标度**（`scale_for(..., layers = ..., tracks = ...)`）：对声明目标拥有最高优先级。
2. **用户全局标度**（普通的 `scale_fill_*()`、`scale_colour_*()`）：覆盖未被认领的图层。
3. **领域预设标度**（如 `geom_gene()` 默认启用的 `scale_fill_strand()` 配色）。
4. **`ggplot2` 自动推断兜底标度**。

| 主题元素 | 控制的线性标尺对象 | 常用调整示例 |
| --- | --- | --- |
| `ggchord.axis.line` | 水平序列坐标轴主线 | `element_line(colour = "grey35", linewidth = 0.4)` |
| `ggchord.axis.ticks` | 沿行排列的主刻度短线 | `element_line(colour = "grey35", linewidth = 0.35)` |
| `ggchord.axis.text` | 坐标数字文字（`1..L`） | `element_text(size = 7.5, colour = "grey20")` |
| `ggchord.axis.text.offset` | 刻度端到数字的物理间距 | `grid::unit(1.8, "mm")` |
| `legend.position` | 组合图例放置位置 | 宽幅用 `"right"`，窄高多行用 `"bottom"` |

当同一幅核心图既需要白底期刊 PDF 又需要深色报告幻灯片时，只需把共享几何层存入 `p_base`，导出前分别叠加 `+ theme_ggchord_publication()` 或 `+ theme_ggchord_dark()`，绝不必复制两套代码。

## 宽幅与竖版共线性图的多图例排版策略 {#legend-layout}

线性共线性图通常呈扁宽矩形（如 `180 × 110 mm`），与正方形环形弦图相比，图例争夺画布空间的方式截然不同：

- **宽幅水平面板（`axis = "x"`）：** 只有 `2–3` 个紧凑图例（如 **Identity (%)**、**Strand**、**Class**）时放在右侧（`legend.position = "right"`）最为利落；如果横向分辨率非常紧张（需要容纳密集的 `60 kb` 刻度与长基因名），果断切换为 `legend.position = "bottom"` 配合 `legend.box = "horizontal"`，把整栏宽度完整归还给基因组主图！
- **窄高竖版面板（`axis = "y"`）：** 始终优先把图例置于底部（`legend.position = "bottom"`），给左右两侧的蛋白注释与刻度留出充裕空间。
- **为每组图例写清带单位的可读标题：** 显式传入 `name = "Identity (%)"`、`name = "CDS strand"` 或 `name = "GC (%)"`，不要把 `identity_pct`、`gc_val` 这类代码列名直接暴露给审稿人，让读者无需翻阅方法段落也能秒懂图意。
严守非数据外观边界：边距、背景、字体大小与图例间距统一由 `theme()` 管理，与数据相关的颜色、断点与引导规则统一交给 `scale_*()`，让配色与风格切换始终干净利落、可整体复用。

### 跨补充图复用的统一样式列表

此外，如果在同一套分析里需要为多组补充图生成统一外观，建议把共享领域标度（`scale_fill_identity_pct()`、`scale_fill_strand()`）与 `theme_ggchord_publication()` 微调参数封装成一个轻量辅助列表（如 `pub_style <- list(...)`），通过 `+ pub_style` 一次附加到每张共线性图对象上，确保整篇论文的所有线性图例、字号与纸感底色完全协调一致。

### 演示幻灯片深色主题（`theme_ggchord_dark()`）的对比度核查

当把共线性图导出到深岩灰背景的报告幻灯片上时，请额外核查所有自定义固定色（如深藏青引物、深灰引线或纯黑比例尺）是否依然足够醒目。把引线色切换为柔和浅灰（`"grey78"`）、把比例尺改为白色，再适当提高主标签字号半磅，即使坐在学术报告厅最后一排也能一眼看清所有核心信息。当右侧同时堆叠三个图例（连续色条 **Identity (%)**、离散符号 **Strand** 与离散色块 **Class**）时，可在 `guides(... = guide_legend(order = ...))` 中显式设定固定上下次序，把最承载定量信息的一致性色条永远放在最顶部，避免每次新增辅助图层时图例位置随机跳动，让整套图组的视觉秩序更加专业沉稳。最后请留意：如果某篇期刊要求将彩色图例同时说明为黑白友好的形状差异，不妨为点位或连线图层同时映射形状、线型与颜色，让色盲读者与灰度打印版本同样能准确无误地读出每一类科学分组，避免任何关键对比仅依赖单一色相区分，从根本上提升发表图表的稳健性与可读性。让整篇论文的同类变量始终复用同一套色标与图例次序，审稿人读图效率也会成倍提升。
