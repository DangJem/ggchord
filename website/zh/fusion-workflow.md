多面板组合会引入单面板图从未遇到过的故障模式：连带拼错了面板名、图例框超出目标画布高度、放大窗口触及序列边界被默默截断，或是子图在宽屏预览里看着挺好、一导出到窄栏期刊 PDF 就文字互撞。与其对着像素猜原因，`ggchord` 为 `ggchord_fusion()` 组合开放了与单图完全相同的测量、诊断与导出工具。

## 使用 `diagnose_ggchord()` 与 `export_ggchord_layout()` 审计组合 {#audit}

`diagnose_ggchord()` 与 `export_ggchord_layout()` 都直接接受 `ggchord_fusion()` 对象以及显式目标设备尺寸（`width`、`height`、`units`、`device`、`dpi`）。传入 `stages = c("source", "geometry")` 可同时检查原始生物学输入与最终毫米级测量布局——包括 `geometry$zoom_regions`，其中记录了每个 `fusion_magnify_auto()` 或 `fusion_magnify_manual()` 声明的原始请求区间、实际外扩窗口、生效显示级别（`"feature"` 或 `"residue"`）、判定原因，以及 `expand` 外扩是否触界（`"complete"` 对比 `"expand_clipped"`）。

{{example:fusion-diagnose-query}}

仔细读懂返回的关键字段：
- `measurement_status = "measured"` 确认此次布局是在真实的 `8 × 4 in` PDF 设备上精确测量的，而非私有估算回退。
- `n_issues = 0` 确认两张面板均无引用错位、边界溢出或标签碰撞问题。
- `detail_start = 70` 与 `detail_end = 560` 体现了 `start = 150, end = 480` 向两端各外扩 `expand = 80 bp` 的结果，而 `start = 150` 与 `end = 480` 依然保持精确未扩的高亮边界。
- `effective_level = "feature"` 与 `level_reason = "explicit_feature"` 清楚记录了为何渲染特征箭头而非字符瓦片。

当某个子面板或根级连接在 `export_ggchord_layout()` 中报错时，Fusion 会把错误精确挂在它的完整 `panel_path` 与 `layer_id` 名下，而其他健康的兄弟面板仍会正常完成导出。这种故障隔离让排查六面板旗舰图的效率远高于追查一段模糊的全局报错栈。

## 为根级图例选择 `render_policy()` {#policy}

需要精细控制跨面板图例如何与面板矩形协商空间时，可直接向 `ggchord_fusion()` 根对象添加 `render_policy(mode = "fixed")`（或 `"adaptive"`）：
- **`mode = "fixed"`**（精心调好字号的发表图常用）：严格尊重你显式指定的 `legend.key.width`、`legend.key.height` 与 `text` 大小。若标签超出手工固定色条长度，函数会发出警告而不会静默缩放一切。
- **`mode = "adaptive"`**：通过 `ggchord_guide_joint_layout()` 迭代评估剩余面板空间；一旦收集后的图例框导致任一自动分配面板窄于 `15 mm`，便会立即报错提醒调整。

留意在六面板旗舰研究（`case-fusion`）中，各总览面板均显式设置了 `render_policy(mode = "fixed")`，从而让共享的 `Identity` 色标始终保持清晰易读的刻度字号，而不会在拥挤布局里被压缩变形。

## 根级图形装饰与安全纸张边距 {#decorations}

你可以直接用 `labs()` 与 `theme(plot.title = ..., plot.margin = ...)` 为 `ggchord_fusion()` 根对象添加发表级标题、副标题、脚注、面板标签与外边距。内部函数 `ggchord_fusion_decoration()` 会构建一个原生 gtable 外壳，隐藏无意义的 `0..1` 占位坐标轴，同时为标题、副标题、脚注与外边距预留精确的物理毫米空间。所有子面板、跨面板连带与收集后的图例框都会渲染在剩余的内层内容视口中，`export_ggchord_layout()` 也会把所有导出边界平移回全画布毫米坐标，确保避障检测与最终文件完全一致。

如果根级标题与外边距把内部组合区压缩到不足 `15 mm`，Fusion 会立即报错停止（`native plot decorations and margins leave insufficient composition space`），绝不会把子图挤成无法辨认的窄缝。

## 按精确目标尺寸预览与导出 {#export}

由于 `grid.draw.ggchord_fusion()` 把整幅组合封装在 `grid::recordGrob()` 中，在不同宽高比下重放同一个图形对象都会按**新设备度量**重建所有面板、区间前沿与贝塞尔控制柄。不过，在任意缩放的 IDE 预览窗格里查看依然可能掩盖真实期刊尺寸下的标签拥挤。迭代阶段请使用带精确物理单位的 `view_ggchord()`，定稿时使用标准的 `ggplot2::ggsave()`：

```r
# Preview at final two-column journal dimensions (180 × 120 mm)
view_ggchord(comp, width = 180, height = 120, units = "mm", device = "png", dpi = 150)

# Export vector PDF and high-resolution raster PNG from the same object
ggplot2::ggsave("fusion-figure.pdf", plot = comp, width = 180, height = 120, units = "mm")
ggplot2::ggsave("fusion-figure.png", plot = comp, width = 180, height = 120, units = "mm", dpi = 300)
```

在定稿任何多面板 Fusion 图形之前，建议逐项走一遍这份五点检查表：
1. 按最终导出尺寸运行 `diagnose_ggchord(comp, width = ..., height = ..., units = ..., device = "pdf")`，确认 `measurement$status == "measured"`。
2. 检查 `export_ggchord_layout(comp, stages = "geometry", ...)$geometry$zoom_regions`，核实 `window_status`、`effective_level` 与精确源边界。
3. 确认所有重复出现同一序列的视图（`coord_sankey()`、分面图、多窗口图）都显式带有 `instance_id` / `facet` / `ring_id` 选择器。
4. 核查相连面板之间的物理走廊（`gap >= 6 mm` 或相对留白 `0.05–0.08`），确保曲线干净避开刻度标签。
5. 以 `100%` 缩放同步检查导出的 **PDF/SVG** 与 PNG，核对字体嵌入、线条锐度以及面板边界处暖象牙白背景的一致性。


## Fusion 导出表与诊断字段全景速查 {#export-tables}

为多面板图编写自动化质检脚本时，`export_ggchord_layout(comp, stages = c("source", "mapped", "statistic", "position", "geometry"), width = ..., height = ..., units = "in", device = "pdf")` 会返回专为组合图设计的结构化字段：

| 导出对象字段 | 内容说明 | 可回答的实际审计问题 |
| --- | --- | --- |
| `measurement$status` | `"measured"` 或估算回退状态 | 面板矩形与字体度量是否真正在目标导出设备上完成实测？ |
| `geometry$zoom_regions` | 原始请求与派生边界、`effective_level`、`level_reason`、`window_status` | `expand` 是否触及边界？为何选择了 Feature 或 Residue 级别？ |
| `geometry$residue_cells` | 真实观测碱基/残基、`column`、`source_pos`、`panel_path` | 内部缺口是否完好保留？每个字母是否绑定到真实源位置？ |
| `geometry$metrics` | 每张面板的测量状态、收敛状态与细化迭代轮数 | 所有叶子面板是否都在无溢出前提下顺利收敛？ |
| `routing_obstacles` | 标题、脚注、坐标轴、图例与标签的实测毫米包围盒 | 根级装饰是否挤压或遮挡了任何跨面板连接路径？ |
| `stage_status` | 按 `panel_path` 索引的各层阶段可用性与报错信息 | 是否有某个兄弟面板悄悄失败而掩盖在成功面板背后？ |

## 清晰定位跨面板局部故障 {#partial-failures}

不同于某个子图出错就整个崩溃、只吐出一行模糊报错栈的简单拼图工具，Fusion 在来源准备与样式构建两个阶段都内置了故障隔离机制：
- 若某条根级 `geom_link_ribbon()` 在美学映射阶段出错，`ggchord_build_fusion_core()` 会重试剩余合法子集（`ggchord_fusion_subset_ribbons()`），让健康兄弟连带在 `diagnose_ggchord()` 中仍保留共享标度与图例。
- 若嵌套组合里的某张叶子面板出错，父级会精确记录它的嵌套 `panel_path` 向量（如 `c("upper", "arc")`）与错误详情，其他健康子面板依然照常完成全部阶段表导出。

在向期刊投稿或发布网站配图前，始终把 `diagnose_ggchord(comp, width = ..., height = ..., units = ..., device = "pdf", action = "report")` 返回的非空 `issues` 表当作可执行排查清单。而在自动化报告构建流水线中，传入 `action = "stop"` 即可把错误级诊断直接转为硬性中止信号，在图形流入排版印刷之前提前拦截断链路径、裁切图例或缺失源坐标。

## PNG、PDF 与 SVG 跨设备一致性核查 {#devices}

不同图形后端对字体宽高的度量略有差异：
- 在 **PDF** 上：涉及紧凑 `identity_pct` 色条或多行基因标签时，务必直接指定 `device = "pdf"` 审计字体度量；PDF 能以纯矢量呈现锐利曲线且无位图锯齿。
- 在 **SVG** 上：在浏览器 `100%` 缩放下核查文字宽度与面板拼接缝隙，确保相邻面板之间的 `ggchord_ivory` 背景无缝衔接。
- 在 **PNG** 上：印刷定稿保持 `dpi >= 300`，屏幕预览用 `120–150` 即可（`view_ggchord()` 默认 `dpi = 150`）；留意由于 `ggchord_fusion()` 从物理设备毫米而非原始像素数推导所有视口，因此 `ggsave()` 在三种设备上都能保持完全一致的物理毫米间距。


## 让多面板脚本保持高效、可复现且易维护 {#repro}

大型多基因组 Fusion 组合往往涉及多张注释表、派生放大窗口与精确的毫米设备测量。以下四个工程习惯可以让脚本在合作者与不同 R 会话之间始终高效稳健：
1. **在绘图辅助函数之外一次性读入数据**：先把 GFF3、BLAST 或比对表解析成内存对象再传入子图构建器，避免在匿名回调里重复调用 `read_*()`。
2. **显式写明 `panel_path`、`layer_id` 与 `instance_id`**：避免使用未命名的 `panels` 列表（`view-1`、`view-2`），也避免在 `ggplot2` 晚于 `ggchord` 加载时容易失效的位置简写 `aes()`。
3. **统一管理导出尺寸参数**：把 `width`、`height`、`units` 与 `dpi` 收拢在同一个具名列表里，供 `diagnose_ggchord()`、`export_ggchord_layout()`、`view_ggchord()` 与 `ggsave()` 共同引用，确保诊断报告始终对应最终保存的那一张图。
4. **随 PDF 一并存档来源溯源表**：整理补充材料时顺手导出 `export_ggchord_layout()$geometry$zoom_regions`（或 `data_report()`），让审稿人无需重跑完整流水线也能逐行核对每个放大窗口与过滤区间。
