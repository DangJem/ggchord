当比对矩阵、序列标识与轨带都承载好正确的生物学信息后，只需完成最后两步收尾即可优雅成稿：**按发布场景挑选最合适的 `theme_ggchord_*()` 预设**，并**按期刊要求的精确尺寸运行 `diagnose_ggchord()` 核验边距**。

## 对比网格图上的 `minimal()`、`publication()` 与 `dark()` 主题 {#themes}

下面在同一段带共有序列行的 `12` 列蛋白比对上，直接对比 `theme_ggchord_minimal()`、`theme_ggchord_publication()` 与 `theme_ggchord_dark()`：

{{example:grid-themes-compare}}

可见 `theme_ggchord_minimal()` 与 `theme_ggchord_publication()` 在亮底上最能突出深色残基字母与细灰网格线，而 `theme_ggchord_dark()` 则自动反白行名与刻度以适配深色汇报幻灯片。正式上台前建议在投影环境下再看一眼对比度。

## `coord_grid()` 完整六参数与无损窗口放大 {#zoom-api}

| 参数名 | 默认值 | 作用说明 |
| --- | --- | --- |
| `ratio` | `1` | 保持残基单元格呈 `1:1` 正方形，文字比例最舒展 |
| `xlim`、`ylim` | `NULL` | 无损视口放大至目标列区间或行范围 |
| `expand` | `FALSE` | 紧贴单元格边缘、避免多余留白缝隙 |
| `clip` | `"on"` | 挂载外侧 `geom_seq_group_label()` 括号时请切为 `"off"` |
| `fit` | `"geometry"` | 紧凑贴合核心网格几何 |

## 主题与导出常见排查 {#zoom-troubleshoot}

- **右侧括号在边缘被切掉：** 在 `coord_grid()` 中设 `clip = "off"` 并加宽右侧 `plot.margin`。
- **残基方砖变成细长竖条：** 确认启用 `coord_grid(ratio = 1)` 并让 `ggsave(width, height)` 大致匹配行列比 `ncols / nrows`。
- **导出后字母退化为纯色块：** 适当加宽画布或在 `layout_grid()` 中减小 `columns_per_line`，让字号稳稳高于 `6 pt`。

## 用 `xlim` 与 `ylim` 无损放大活性中心口袋窗口 {#grid-xlim}

前面（`3.8.3`）提到过一个隐蔽细节：用 `substr(raw_aln$strings, 316, 335)` 直接截取字符串会把列号重置成 `1..20`。如果你想放大第 `316..335` 列同时保留**真实的原始比对列号（`316..335`）**，只需把完整 `aln` 对象传给 `ggchord(aln)`，并用 **`coord_grid(xlim = c(315.5, 335.5))`** 做视口缩放！这样所有叠加高亮框、标识与保守柱都会严丝合缝锁定在原始全长坐标上。

## 缩放整数列时前后各扩 `0.5` 避免边格被切成一半 {#half-tile-pad}

记牢这个直观几何事实：第 `k` 列的方形单元格以整数 `k` 为中心，左右边界分别落在 `k - 0.5` 与 `k + 0.5`！如果直接写 `xlim = c(316, 335)`，最左列 `316` 与最右列 `335` 会被劈成半格；改成 **`xlim = c(315.5, 335.5)`** 就能完整保住两端方格的整洁边框。

## 用 `diagnose_ggchord()` 在最终导出尺寸下核验网格图排版 {#grid-diagnose}

哪怕在 `10 in` 电脑预览窗里无懈可击的 `20` 列网格图，缩到 `3.5 in` 期刊单栏 PDF 时也可能突然发生轻微裁切。定稿导出前顺手调用 **`diagnose_ggchord(p, width = 7, height = 4.5, units = "in", action = "report")`**，就能按出版社要求的精确物理尺寸完成客观体检，提前排查刻度碰撞与边缘越界。

## 按场景挑选 `theme_ggchord_minimal()`、`publication()` 与 `dark()` {#grid-theme-guide}

日常探索、网页教程与 HTML 报告首选 **`theme_ggchord_minimal()`**，通透留白让多轨带网格轻盈耐看；正式期刊 PDF 首选 **`theme_ggchord_publication()`**，克制的字体与底置图例能与相邻统计图和谐并排；而 **`theme_ggchord_dark()`** 专供深色汇报幻灯片，上台前记得在真实投影环境下核验一次深底文字反差。

## 按行列比 `ncols / nrows` 合理估算 `ggsave()` 导出尺寸 {#grid-aspect-calc}

由于 `coord_grid(ratio = 1)` 强制每个残基格为端正正方形，一段 `30` 列、`8` 行的比对天然呈 `3.75 : 1` 横向长矩形。估算时给左侧行名留出 `~1.2 in`、给每个折行块上方的 `geom_logo()` 与保守轨留出 `~1.5 in`，就能像 `case-grid.R`（`30` 列 × `2` 块）一样一次算出舒展均衡的物理画布。

## 首选矢量 PDF 或 SVG 保障单字符与空位线锐利印刷 {#grid-vector-export}

与动辄数十万圆点的未分箱 `k`-mer 点阵图不同，常规序列网格图通常只含 `100` 到 `2,000` 个干净矢量方砖，导出为 **PDF（`device = "pdf"`）** 或 **SVG（`svglite::svglite()`）** 不仅瞬时完成、体积轻巧，放大到 `300%` 校样时每个字母、空位短线、logo 曲线与列刻度依然清晰锐利。

## 让 `ggchord` 网格图字体与配套插图统一 {#grid-font-match}

直接在 `theme_ggchord_publication(base_size = 11, base_family = "Arial")` 中指定 `base_family`（或期刊要求的字体）与论文其他插图一致的无衬线字体，让行名、刻度、轨带标题与图例在整篇稿件里浑然一体，告别不同脚本字体各吹各调的拼凑感。

## 安全使用 `clip = "off"` 防止外侧括号与长标题被裁切 {#grid-clip-off}

使用 `xlim` / `ylim` 放大窗口时保持默认的 `clip = "on"`，让边界干脆整齐；仅在挂载外侧 `geom_seq_group_label(bracket = TRUE)` 括号或外延标注时切换为 **`clip = "off"`**，并同步留足 `plot.margin`，防止外圈元素跑出 PDF 页面边界。

## 配合多轨带比对理解 `coord_grid()` 的 `fit` 适配行为 {#grid-fit-modes}

默认情况下，`coord_grid()` 使用 `fit = "geometry"`，紧紧贴合残基网格本身，并由外挂的 `layout_track()` 与行名顺畅占用外侧留白。切换 `fit` 前务必先看一眼渲染预览，确认每个单元格仍保持端正正方形（`ratio = 1`）且各侧轨带没有被异常压缩。

## 结合 `map_ggchord_position()` 精准验证网格列显示位置 {#grid-map-display}

如果你想为交互式网页 SVG 悬停提示或矢量排版中的外加指示箭头精准锁定第 `15` 列，`map_ggchord_position()` 能在指定 `width` 与 `height` 下给出确定性的归一化显示坐标，彻底告别凭肉眼微调 `A`、`B` 外部标签像素。

## 适度调节 `base_size` 让行名、刻度与残基比例协调 {#grid-basesize}

在 `7–9 in` 宽度、每块 `15–30` 列的常规图里，默认 `base_size = 11` 比例恰到好处；若要在双栏页里排进 `45–60` 列，只需在 `theme_ggchord_publication(base_size = 9.5)` 中把 `base_size` 轻轻下调到 `9` 或 `9.5`，即可让行名更纤细、为残基方格腾出宝贵横向空间。

## 导出时保持合理宽高比防止 `geom_logo()` 字母变形 {#logo-export-ratio}

序列标识字母是按列宽与轨带高度缩放的矢量多边形。如果把 `20` 列带 logo 的横宽比对硬塞进 `4 × 9 in` 竖长画布，字母会被挤成难看的细针！保持导出画布大致匹配网格天然的宽扁比例（例如 `20 × 6` 网格配 `9 × 5.5 in`），每个标识字母都会舒展挺拔。

## 发给合作者审阅前做一次三秒视觉自检 {#theme-draft-qa}

参照 `grid-themes-compare.png` 做三秒自检：确认左侧行名（`Ref`、`S2`、`S3`）与第 `1` 列之间留白清爽；确认底部 `Consensus` 行一眼可辨；确认深色字母在每块底色上都反差鲜明；确认背景色契合目标载体（论文 PDF 用纯白或暖米白，深色演讲用深炭灰）。

## 用 `ggchord_fusion()` 将全长鸟瞰与催化口袋放大上下拼合 {#grid-fusion-overview}

展示长达 `300` 个残基的完整酶家族时，上方放一张 `geom_grid(representation = "tile")` 全长条形码总览（一眼尽览全部保守块与大段空位），下方用 `ggchord_fusion()` 紧接一张 `coord_grid(xlim = c(315.5, 345.5))` 的 `"tile_text"` + `geom_logo()` 催化口袋特写！宏观全局与残基细节一举两得。

## 保持 `expand = FALSE` 确保网格边缘与上下轨带严丝合缝 {#expand-track-flush}

只要挂载了 `layout_track()` 柱轨或 `geom_logo()`，请务必在 `coord_grid()` 中保持默认 **`expand = FALSE`**！随意打开 `expand = TRUE` 会在第 `1` 与第 `L` 列边缘塞进多余空白。

## 适度预留 `plot.margin` 避免期刊排版二次裁切 {#journal-crop-margin}

导出终稿 PDF 前给四边留出柔和的 `8–12 pt` 缓冲（`theme(plot.margin = margin(...))`），防止期刊排版系统在嵌入页面时削掉最右列边框或底部刻度数字。

## 同时导出矢量 PDF 终稿与 `300 dpi` PNG 审阅副本 {#dual-export-grid}

投稿系统偏好锐利的矢量 PDF，而合作者日常讨论则偏好即点即看的 `300 dpi` PNG；用完全相同的 `width`、`height` 与 `units` 同步导出两份，既省心又绝对一致。

## 先核对目标列区间再执行无损 `xlim` 放大 {#verify-zoom-map}

锁定 `coord_grid(xlim = c(a - 0.5, b + 0.5))` 之前，先核实催化口袋两侧锚点残基的准确列号，确保放大视野端庄完整地囊括核心功能区。

## 窄单栏导出时检查离散图例是否发生挤压 {#grid-narrow-legend}

当网格图带有离散基序图例并选用 `theme_ggchord_publication()` 时，核对底部横向图例项是否工整排成一至两行，避免文字溢出右边界。

## 避免混用散落 `theme()` 覆写破坏深色主题对比度 {#avoid-mixed-dark}

为学术报告切至 `theme_ggchord_dark()` 时，记得清理旧印刷草稿里写死的 `colour = "black"` 覆写，确保轴标题、行名与刻度均能自动适配深色背景。

## 确保无损 `xlim` 放大窗口涵盖正文引用的关键残基 {#zoom-cite-match}

把每幅放大 `coord_grid()` 面板的左右端刻度直接对照正文结果段引用的残基范围，保证文字叙述与图示边界完全一致。

## 合理设定预览 PNG 的清晰分辨率 {#grid-png-dpi}

日常沟通草图存为 `144–150 dpi` 即可兼顾轻巧与清楚，正式期刊栅格附稿则统一使用 `300 dpi` 与完全一致的物理英寸尺寸。
