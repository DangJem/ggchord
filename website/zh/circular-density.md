一张高密度质粒图往往容得下几十条弯曲特征箭头，却很难同时把所有名字舒舒服服地印在周界上。与其删掉真实特征或把字号缩到看不清，不如**保留全部实体形状**，再系统运用 `ggchord` 的**子集标签筛选**、**区域预设**、**重复聚合**以及**实测尺寸布局诊断**。

## 只给精选子集加标签，绝不丢弃实体特征 {#geometry}

下例中三条重叠区间挤在 `24–32` 碱基附近。让 `geom_feature(id = "features")` 完整绘制**全部三条**特征以忠实保留车道几何，再通过稳定键 **`feature_id`** 只将第 1、第 3 行传入 `geom_feature_label(layer = "features")`：

{{step:feature-subset-labels:names}}

运行完整示例并顺着每根细腻引线精准追回各自对应的同心车道：

{{example:feature-subset-labels}}

这套原则平滑扩展至 `pUC19` 或 `pETDuet-1` 等真实载体：隐藏冗余 `"hypothetical"` 文字，绝不会删改质粒上的任何真实物理箭头！

## 用 `repeats = "collect"` 合并拥挤的同名重复标注 {#repeats}

当两处或多处邻近特征共享完全相同的文字（例如 `pRep` 上 `120–140` 与 `145–165 bp` 处的两个 `EcoRI` 位点），可在 `geom_feature_label()` 中传入 **`repeats = "collect"`**：

{{example:circular-repeats-collect}}

从上方实渲 PNG 建立一个诚实预期：**`repeats = "collect"` 会在标注真正互相挤压争抢空间时，将相邻同名标签收拢进共享括号。** 在这个空旷的 `1,000 bp` 圆环上，两枚 `EcoRI` 标签本身毫无拥挤冲突，因此 `ggchord` 保留了各自直指对应色条的清晰引线；一旦换到排满 `40+` 元件的高密度真实载体，`repeats = "collect"` 便会自动聚合邻近同名标注以省出宝贵外圈留白！

## 驾驭高密度真实质粒图的三大主力控制 {#full}

从教学小环迈向 [pUC19](case-circular.md) 或 [pETDuet-1](plasmid-duet.md) 这类 13 个真实载体发表图时，下面三项参数扛起大半重任：

1. **`layout_annotations(preset = "circular_inside")`：** 启用专为环状质粒调优的内外联动标注预设。
2. **`geom_feature_label(..., repeats = "collect")`：** 把拥挤的同名注释合并进共享括号并标注数量，避免重复标签互相叠压。
3. **`label_layout_repel(region = "on_feature", fallback = c("inside", "outside"))`：** 优先尝试把短名称直接印在特征弧条*身上*；仅当弧条过窄放不下时，才优雅回退至环内标注或环外虚线折线引线！

## 按真实导出尺寸执行程序化布局审计 {#size}

千万别只凭 RStudio 缩略窗里的截图判断质粒图是否安全。用最终投稿的目标尺寸（如 `160 × 160 mm` PDF）依次运行 **`measure_ggchord_layout()`**、**`diagnose_ggchord()`** 与 **`map_ggchord_position()`**：

{{example:circular-diagnose-query}}

检查上方实测输出：**`issues = 0`**，并且查询 `source_position = c(1, 250, 500, 750)` 精准返回了 PDF 画布上的四个罗盘顶点——`1` 居 12 点钟（`x = 0.509, y = 0.967`）、`250` 居 3 点钟（`x = 0.862, y = 0.553`）、`500` 居 6 点钟（`x = 0.509, y = 0.137`）、`750` 居 9 点钟（`x = 0.153, y = 0.551`），状态全部为 **`status = "available"`**！

## 拥挤环形标注常见排查 {#density-troubleshoot}

- **`diagnose_ggchord()` 报告未放置或越界标签：** 将 `coord_circular(radius = ...)` 略微下调（如从 `0.86` 调至 `0.78`），开启 `fallback = c("inside", "outside")`，或适度放宽导出画布（如 `width = 10, height = 8, units = "in"`）。
- **精选标签指错了特征弧条：** 确认 `geom_feature()` 与 `geom_feature_label()` 均在 `aes()` 里映射 **`feature_id`** 且 `id = "features"` 与 `layer = "features"` 严格匹配。
- **顶部外圈两个短名称贴碰：** 调大 `label_layout_repel()` 中的 `padding`，或先从标签表里剔除非核心小元件（保留其图形实体）。
- **自动化脚本断言 `status == "ok"` 失败：** 这是 `map_ggchord_position()` 真实返回的状态字符串 **`status == "available"`**。

## 读懂 `layout_annotations(preset = "circular_inside")` 的关键参数 {#layout-presets}

给 **`pETDuet-1`** 或 **`pcDNA3.1(+)`** 这类含 `20–40` 个元件的高密载体排标签时，**`layout_annotations(preset = "circular_inside")`** 会统筹协调环心留白（`center_radius`、`center_padding = 2 mm`）、标签带间距（`band_gap = 1 mm`）与失败策略（`on_failure = "error"` 或 `"warn"`）。保留默认的 **`on_failure = "error"`** 能确保任何关键抗性基因或启动子绝不会因轻微碰撞而悄无声息地从论文插图里消失！

## 用简洁的 `dplyr` 规则精选高密度标签表 {#curate-labels}

在动念缩小字号之前，先在 `dplyr` 里把标签表梳理干净：

- **保持实体图形百分之百完整：** 始终把**完整 `features` 表**传给 `geom_feature(id = "features")`，确保所有同心车道、CDS 与短调控元件忠实反映载体全貌。
- **只精简文字，不删特征：** 仅将精选子集传给 `geom_feature_label(layer = "features")`——例如暂时隐藏次要 `primer_bind`、重复 `RBS` 或 `"hypothetical"` ORF，并像 `case-circular-rings.R` 那样用 `dplyr::case_when()` 把冗长全称优雅缩写（如 `"CMV immediate-early enhancer"` → `"CMV enh."`）。
- **守住舒适可读字号（`3.0–3.5`）：** 精简短名在缩略图、印刷 PDF 与宽幅幻灯片上都能毫不费力地扫读！

## 为何 `diagnose_ggchord()` 测量必须锁定真实投稿设备与尺寸 {#measure-device}

不同图形设备（`png()`、`pdf()` 与 `svglite()`）对字符宽度的计算存在细微差异。务必把**最终投稿的真实格式与宽高**传入 `measure_ggchord_layout(p, width = 160, height = 160, units = "mm", device = "pdf")`。只要该目标尺寸下 `diagnose_ggchord(m)$issues` 为 `0` 行，就能确保上传期刊系统后绝不会冒出意外撞字或切边！

## 优雅化解多克隆位点（MCS）密集扎堆 {#mcs-density}

哪怕在整体非常清爽的 `pUC19` 上，**`10` 个酶切位点也往往挤在短短 `60 bp` 的 MCS 弧段内！** 最有效的解法是**按类别做内外分流**：`geom_primer_label()` 外放（`region = "outside"`），`geom_cuts_label()` 内放（`region = "inside"`），并且除非专门制作全酶切诊断图，否则优先只展示**唯一单酶切位点**（`add_count(enzyme) |> filter(n == 1)`），瞬间让拥挤区段重获呼吸感！

## 按特征长度与拥挤度明智选择 `"on_feature"`、`"inside"` 与 `"outside"` {#region-choice}

不同长度与密度的质粒元件各自契合最自然的标注停靠区：

| 元件类型 | 推荐 `label_layout_repel(region = ...)` | 推荐 `fallback` 顺序 |
| --- | --- | --- |
| 长编码基因（`3–5 kb` 质粒上 `> 600 bp`） | `"on_feature"` | `c("inside", "outside")` |
| 中等启动子或复制起点（`150–500 bp`） | `"inside"` | `c("outside")` |
| 短小单酶切位点或测序引物 | 引物 `"outside"` / 酶切 `"inside"` | 彻底内外分流！ |
| `200 bp` 短弧内挤了 `5+` 个元件 | `"outside"` 配 `fit = "wrap"` | 适度增大 `offset`（`5–8 mm`） |

把 **`region = "on_feature"` 与 `fallback = c("inside", "outside")`** 配合使用最为省空间：像 `AmpR`、`lacZ` 这样宽敞的长基因直接把名字稳稳印在自家箭头身上，把宝贵的环外折线槽位完全让给短小启动子和限制性酶切位点！

## 在迭代调试与定稿阶段切换 `on_failure = "warn"` 与 `"error"` {#on-failure}

早期**探索排布草稿**时，可临时设为 `layout_annotations(on_failure = "warn")`，让整张图先顺利渲染出来以便一次性看全所有拥挤区域，不必修一个报错跑一次。但**在最终发表导出前务必切回默认 `on_failure = "error"`**，用硬门禁确保没有任何关键标注被悄悄丢弃！

## 读懂 `map_ggchord_position()` 在圆环上的归一化输出坐标 {#circular-map-check}

留意 `circular-diagnose-query` 的实测输出：`pDiag 1`、`250`、`500` 与 `750` 恰好围出中心在 `(x = 0.509, y = 0.552)`、半径 `~0.41` 的严格正十字。这份确定性的物理坐标查询不仅支持自动化回归核验，也能直接驱动交互式 SVG 悬停提示或精准外部标注定位，彻底告别拍脑袋猜像素！

## 在 `layout_annotations()` 中微调 `center_radius`、`center_padding` 与 `band_gap` {#annotation-radii}

在环内承载数十条标签的高密度质粒上，`layout_annotations()` 依靠三个直观的几何参数统筹内部标签求解：`center_radius` 为质粒名称与总长度预留干净的中心圆盘，`center_padding` 在圆盘外围增加一圈安全缓冲带防止引线擦碰文字，`band_gap` 则负责把同心分布的标签带彼此清晰隔开。只要把 `band_gap` 轻轻增大 `0.5 mm`，原本密不透风的径向梯子就能拆解出清爽层次；而当质粒名称较短时，略微收窄 `center_radius` 还能为环内多腾出一圈标注空间。

## 按真实 `width`、`height` 与 `units` 逐条核查 `diagnose_ggchord()` 报告 {#diagnose-exact-size}

调用 `diagnose_ggchord(plot, width = ..., height = ..., units = "in", action = "report")`，可以在期刊要求的精确物理尺寸下运行完整布局求解器，彻底摆脱凭屏幕预览瞎猜的习惯。因为文字字号以磅为单位保持绝对大小，而圆环直径会随画布缩放，一个在 `8 × 8 in` 下零问题的布局，缩到 `4 × 4 in` 时很可能会突然报告拥挤或标签被舍弃。务必将 `diagnose_ggchord()` 与最终 `ggsave()` 保持同一组尺寸参数，认真检查返回的问题数量与状态行，并通过精简标注表或调整 `preset` 真正消除拥挤，而不是把警告关掉了事。

## 在自动化出图流程中区分 `action = "report"` 与严格阻断策略 {#diagnose-action}

在探索性排版阶段，使用 `action = "report"` 可以交互式查看拥挤诊断并横向比较两套标签预设，不会频繁中断脚本运行。而当图表定稿并纳入论文自动化重绘流程后，把严格诊断与 `layout_annotations()` 的 `on_failure = "error"` 结合起来，就能确保上游注释表一旦发生意外扩张（例如新版 GenBank 文件新增了十个预测 ORF），绝不会把裁切或重叠的标签悄悄带进最终投稿成图。

## 跨质粒起点核验 `map_ggchord_position()` 的坐标往返映射 {#map-origin-roundtrip}

在信任任何脚本自动生成的标注表或外部高亮叠加层之前，不妨选取四个方向锚点——碱基 `1`、大约 `L/4`、`L/2` 与 `3L/4`——传入 `map_ggchord_position(plot, data, from = "source", to = "display")`。确认每一行都返回 `status = "available"`，且四个点在画布上的角度顺序完全符合你设定的 `start_angle` 与 `direction`。这个不到一秒钟的轻量体检，足以拦截序列旋转错位、意外重复 ID 以及方向假设相反等隐蔽问题。

## 为什么折叠冗余重复标签优于把字号缩到 `6 pt` 以下 {#hide-vs-shrink}

面对密集质粒上的二十个相同重复序列或六份接头标签时，很多作者的第一反应是不断缩小字号到 `4–5 pt`，强行把每个字符串塞进版面。但在正式印刷中，低于 `6 pt` 的文字几乎无法辨认，也无法通过期刊美编检查。改用 `geom_feature_label()` 的 `repeats = "collect"` 参数，可以在圆环上完整保留每一条真实特征轮廓的同时，只在拥挤处智能折叠重复文字标签，既守住了科学完整性，也保住了版面可读性。
