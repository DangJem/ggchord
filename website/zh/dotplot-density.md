真实科研点阵图很快会撞上两个现实问题：**视觉过绘**（数万个散点或粗重 HSP 叠成一片实心色块）与**坐标核验**（需要在最终印刷尺寸下用程序精确反查源坐标对应的画面位置）。本节将 `ggchord` 主题对比与 `diagnose_ggchord()`、`map_ggchord_position()` 确定性体检结合起来，帮助你把探索图打磨成经得起出版检验的成图。

## 对比点阵图上的 `minimal()`、`publication()` 与 `dark()` 主题 {#themes}

按发布媒介直接选用合适主题，远比手工堆砌几十行 `theme()` 覆写来得稳妥。下面在完全相同的双噬菌体比较上并排对比 `theme_ggchord_minimal()`、`theme_ggchord_publication()`（底部横向图例为矩阵留出最大宽度）与 `theme_ggchord_dark()`（汇报演示高对比度）：

{{example:dotplot-themes-compare}}

重点留意 `theme_ggchord_publication()` 的底部 `Identity (%)` 图例位置：当一张正方形 `4 × 4` 矩阵放进期刊单栏时，横向图例能省出宝贵宽度；而在宽屏演示幻灯片里，`theme_ggchord_minimal()` 与 `theme_ggchord_dark()` 的右侧竖向图例则更为舒展。

## 按精确导出尺寸执行布局诊断与双轴坐标反查 {#diagnose}

在 `coord_dotplot()` 上，**`diagnose_ggchord()`** 可以按期刊要求的精确物理尺寸（`width = 6, height = 5, units = "in"`）执行完整布局检测。同时务必记牢经 `R/` 源码核实的精确契约：**点阵图调用 `map_ggchord_position()` 时必须显式指定 `axis = "x"` 或 `axis = "y"`**，输入表需包含 **`source_seq_id` 与 `source_position`** 两列，查询横轴时在 `x` 返回归一化 `0..1` 坐标（`y = NA`），查询纵轴时在 `y` 返回（`x = NA`）：

{{example:dotplot-diagnose-query}}

核对这四行真实实测输出：`Q 1` 精准落在 `x = 0.000`、`Q 500` 落在 `x = 0.4995`、`S 1` 落在 `y = 0.000`、`S 400` 落在 `y = 0.4994`——每一行均返回 `status = "available"` 且 `issues: 0`。这些确定性的归一化坐标，让你可以在自动化脚本里零误差验证轴方向、拼接偏移或交互式 SVG 悬停锚点。

## 高密度点阵图的五条防过绘实战法则 {#anti-overplot}

| 常见过绘瓶颈 | 在 `ggchord` 中的最优解法 |
| --- | --- |
| `> 50,000` 原始 k-mer 命中 | 像 `case-dotplot.R` 一样改为二维分箱（`geom_tile()` 或 `geom_point()`） |
| 背景散点遮盖主干 HSP | 先画低透明度底层点（`geom_dotplot_point(alpha = 0.25–0.35, size = 0.35)`），再叠 `geom_dotplot_segment()` |
| 低一致性噪声挤满单元格 | 用 `filter_ggchord_links()` 明确过滤，并在图注写明阈值与保留数 `n` |
| 粗主线盖住紧邻微小倒位 | 控制 `linewidth` 上限（`<= 1.8`），并将关注命中排在最后绘制 |
| 矢量 PDF 体积暴涨到数十 MB | 先将背景点分箱聚合或栅格化，再导出终稿 PDF/SVG |

## 面向印刷与演示的高清导出核验 {#export-qa}

对于稀疏 HSP 线段图与小规模 `k`-mer 演示，终稿首选矢量 **PDF（`device = "pdf"`）或 SVG（`svglite::svglite()`）**，放大到 `200%` 依然锐利无比。若确实要展示 `100,000+` 未分箱 `k`-mer 散点，建议改存 `300 dpi` PNG（或先二维分箱成 `geom_tile()` / `geom_point()` 再出 PDF），防止 PDF 阅读器渲染卡顿。

## 诊断与坐标反查的常见报错排查 {#diag-troubleshoot}

- **报错 `map_ggchord_position(): supply a Dotplot axis`：** 在 `coord_dotplot()` 上必须显式指定 `axis = "x"` 或 `axis = "y"`。
- **报错 `missing required column(s): source_seq_id, source_position`：** 将查询表列名改为 `source_seq_id` 与 `source_position`（不要写成 `seq_id` / `pos`）。
- **明亮会议室里深色主题辨认困难：** 演示大厅光线充足时优先换回 `theme_ggchord_minimal()`。
- **`status` 返回 `"unavailable"`：** 核实查询的 `source_seq_id` 是否确实出现在 `x_order`（对应 `axis = "x"`）或 `y_order`（对应 `axis = "y"`）中。

## 理解 `diagnose_ggchord()` 如何按物理导出尺寸测量点阵图 {#diag-physical}

调用 `diagnose_ggchord(p, width = 6, height = 5, units = "in", action = "report")` 会在你指定的真实印刷物理尺寸下运行完整布局构建，彻底告别靠屏幕缩放窗目测的盲区。它返回的结构化诊断结果里，`issues` 表会明确列出标签碰撞、越界裁切或几何不可行等隐患。养成在终稿导出前确认 `nrow(diag$issues) == 0` 的习惯，就把主观肉眼检查升级成了可审计的质量门禁。

## 为什么点阵图调用 `map_ggchord_position()` 必须指定 `axis = "x"` 或 `axis = "y"` {#map-axis-why}

不同于单轴共线性图或环形图（每个碱基位置在骨架上对应唯一坐标 `(x, y)`），点阵图会把序列分别投影到**两条彼此正交的独立坐标轴**上——同一条 `source_seq_id` 完全可能同时出现在横轴与纵轴！因此要求显式传入 **`axis = "x"`** 或 **`axis = "y"`** 能彻底消除歧义：查询横轴时把归一化 `0..1` 结果填在 `x` 列（`y = NA`），查询纵轴时填在 `y` 列（`x = NA`）。

## 用归一化 `0..1` 坐标反查核验 `x_gap`、`y_gap` 与方向 {#map-gap-check}

不妨在 `4 × 4` 矩阵里用 `axis = "x"` 分别查询每条序列的 `source_position = 1` 与 `source_position = length`。看到 `Q 1` 落在 `0.000`、`Q 500` 落在 `0.4995`，即可确信当前确为正向排布（`x_orientation = 1`）；一旦翻转为 `x_orientation = -1`，这两个归一化坐标也会随之精准对调！自动化出图管线正是靠这项轻量体检拦截意外的轴翻转失误。

## 按受众在 `minimal()`、`publication()` 与 `dark()` 间切换 {#theme-audience}

日常探索脚本、网页教程与宽屏报告优先用 **`theme_ggchord_minimal()`**，右侧竖向色标条紧贴正方形矩阵十分利落；正式期刊投稿 PDF 与单栏插图首选 **`theme_ggchord_publication()`**，底部横向图例能把最大宝贵宽度让给矩阵本身；而 **`theme_ggchord_dark()`** 专供深色演示幻灯片使用，上台前最好在投影环境下核对一次分隔框对比度。

## 叠加原始散点与 HSP 线段时科学分配透明度 {#alpha-balance}

在彩色 HSP 线段底下叠铺精确 `k`-mer 散点时（参考 `dotplot-marginal-tracks`），核心秘诀是拉开主次对比：让底层词点保持纤细半透明（`alpha = 0.25–0.35`、`size = 0.35`），让表层 HSP 线段保持饱满锐利（`linewidth = 0.8–1.1`）。读者第一眼会稳稳抓住主干共线性对角线，凑近细看时又能读出细腻的背景重复纹理。

## 定稿前用色盲与灰度视角快速核验点阵图可读性 {#cb-check}

内置的 `scale_colour_identity_pct()` 渐变色带以及本书示范的灰蓝（`#2B5C7A`）对赤陶橙（`#B54F39`）正负链配色，在红绿色觉障碍与黑白复印件中都能维持清晰反差。务必避开彩虹色阶以及纯红配纯绿的 `+` / `-` 方向配色，以免正向与反向倒位在灰度印刷稿中混成一团。

## 控制大规模词匹配图的矢量体积与打开速度 {#pdf-weight}

包含 `300,000` 个独立 `geom_dotplot_point()` 圆点的矢量 PDF 虽然能导出成功，但体积往往会飙破 `40 MB`，拖慢甚至卡死投稿系统！只要命中总数跨过 `30,000–50,000` 门槛，果断改用 `1 kb`（或 `500 bp` / `150 bp`）`geom_tile()` 或 `geom_point()` **二维分箱聚合**（参考 `case-dotplot.R`），不仅能把文件体积猛砍 `98%`，还能让密度热点比堆叠黑团更加一目了然。

## 在自动化图表重绘脚本中接入 `diagnose_ggchord()` 守门 {#diag-ci}

使用 `Makefile`、Snakemake 或 `targets` 管理可复现出图的课题组，常在初稿完成后数月更新基因组组装版本。只需在脚本末尾加上两行轻巧检查（`diag <- diagnose_ggchord(p, width = 6, height = 5, units = "in", action = "report"); stopifnot(nrow(diag$issues) == 0)`），只要上游比对变化引发新拥挤或轴异常，构建流程就会第一时间主动报警拦截。

## 上台汇报前核验 `theme_ggchord_dark()` 在真实投影上的表现 {#dark-slide-check}

深色背景在笔记本屏幕上看似酷炫，但在偏亮的学术报告厅投影仪下，细弱刻度和低透明度散点极易被冲淡隐形。若打算在报告中使用 `theme_ggchord_dark()`，建议适当调高 `geom_dotplot_segment(linewidth = ...)`（`1.0–1.3`）、避免深蓝压深灰的低对比搭配，并在导出 PNG 后退后几米目测确认后排观众也能看清每条微弱倒位。

## 梳理 `geom_dotplot_point()` 与 `geom_dotplot_segment()` 并存时的图例 {#mixed-legends}

把单色 `k`-mer 词点铺在按相似度上色的 HSP 底下时，务必把 `geom_dotplot_point()` 的 `colour` 写成固定值（放在 `aes()` 之外），避免生成多余的常量图例，让图例区只保留清爽的 `Identity (%)` 标度。背景词点的含义只需在图注里用简短半句话交代清楚即可。

## 用 `map_ggchord_position()` 核验手工添加的断点注记 {#annotate-check}

想在多序列矩阵上加一条垂直参考线（`geom_vline()`）标出 `20,000 bp` 处的重排断点时，先用累计长度公式或 `map_ggchord_position()` 核实其在连续轴上的精确坐标，而不是凭肉眼瞎猜位置。这样哪怕日后调宽了 `x_gap` 或重排了序列顺序，标注线也能始终精准钉在 `20,000 bp` 上。

## 切勿对精确碱基点阵图施加随机抖动或平滑曲线 {#no-jitter}

不同于可以用 `geom_jitter()` 拆散重合点的统计学散点图，基因组点阵图上的每一个 `(pos, pos2)` 都代表真实确定的碱基坐标。随意施加随机抖动或拟合平滑曲线，只会捏造虚假坐标并模糊真实的单碱基重复间距！遇到密集区域时，正确解法永远是**调低透明度（`alpha`）**、**缩小点径（`size`）**或**二维分箱聚合**。
