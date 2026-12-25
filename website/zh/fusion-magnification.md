跨面板的 `geom_link_ribbon()` 连带固然能连接任意两个匹配区间，但“总览到局部放大”是科研绘图里极为高频的模式，因此 `ggchord` 专门提供了两个构建器：**`fusion_magnify_auto()`** 直接从总览图自动派生放大细节窗口，而 **`fusion_magnify_manual()`** 则用来配对两张由你自行准备的图形——既可独立调用生成双面板放大图，也可作为 `+` 图层加入更大的多面板 `ggchord_fusion()`。两者都会记录正式的放大元数据（`geometry$zoom_regions`），在总览图上高亮源区间，并绘制清晰的区间或边框连接线。

## 使用 `fusion_magnify_auto()` 自动派生细节面板 {#auto}

当细节视图只是把未分面总览图中**已有的同一组图层**放大查看时，`fusion_magnify_auto()` 可以免去重复构图。只需传入总览图与包含规范一基闭区间列（`seq_id`、`start`、`end`）的非空 `region` 数据框。先观察包含两个特征（`20–35 bp` 与 `60–75 bp`）的完整环形总览图 `R`（100 bp）：

{{step:fusion-auto-interval:overview}}

调用 `fusion_magnify_auto(overview, window, level = "feature")` 会在 `R` 上定位 `15–40 bp`，自动派生出线性 `coord_collinear()` 细节窗口，保留窗口内的特征（`20–35 bp`），裁掉窗口外的特征（`60–75 bp`），并用半透明放大锥体连接两张面板。独立调用时默认采用两列布局（`layout_fusion_grid(ncol = 2, widths = c(2, 1))`）与 `guides = "collect"`。

{{example:fusion-auto-interval}}

在内部，`fusion_magnify_auto()` 会复制源图而不修改原对象，对未改变的图层直接复用准备好的输入缓存，克隆兼容的布局参数（`gap`、`radius`、`curvature`、`align`），并在切换到线性细节坐标时自动移除仅适用于圆环的中心装饰（`label_kind = "sequence"`、`anchor = "center"`）。若源图包含不受支持的第三方图层，函数会抛出清晰错误并引导改用 `fusion_magnify_manual()`。

## 使用 `fusion_magnify_manual()` 配对自定义细节图 {#manual}

很多时候，细节面板需要展现总览图上过于拥挤而无法绘制的**新证据**——例如限制性酶切位点（`geom_site()`）、基因标签或完全不同的视觉编码。此时只需分别构建总览图与窗口化的细节图，再调用 `fusion_magnify_manual(overview, detail, region)` 配对即可。先查看在 `15–40 bp` 窗口内单独标出 `25 bp` 位点的线性细节图：

{{step:fusion-manual-interval:detail}}

现在将它与环形总览图配对连接：

{{example:fusion-manual-interval}}

独立调用 `fusion_magnify_manual()` 时默认使用 `guides = "keep"`，避免细节面板的自定义图例在未经显式要求的情况下与总览图图例混淆（需要合并时可显式传入 `guides = "collect"`）。留意两张面板仍须完整展示**完全相同的源区间**（`R 15–40 bp`）：若细节窗口提前结束在 `38 bp`，`ggchord_fusion()` 绝不会猜测连接位置，而是立即报错指出区间不匹配。

## 在多面板 Fusion 中以图层语法添加放大指示 {#layer-syntax}

当整幅图已经包含三张或更多面板（如六面板旗舰研究）时，不需要层层嵌套独立调用；只需先构建完整的 `ggchord_fusion()` 组合，再把 **`+ fusion_magnify_manual(from = ..., to = ..., region = ...)`** 直接作为根级图层添加，指明源面板与目标面板路径即可。

{{example:fusion-manual-layer}}

在 `+` 图层模式下，应提供 `from` 与 `to`（不再传 `overview` 与 `detail`），并把 `layout` 与 `guides` 留在外层 `ggchord_fusion()` 上。你可以在同一个根对象上叠加多个 `+ fusion_magnify_manual(...)` 声明（例如同时声明 `D -> E` 与 `E -> F`），每个声明都会获得唯一 ID（`"fusion-magnify-1"`、`"fusion-magnify-2"` 或显式指定的 `id = ...`）。

## 装饰参数与连接线几何 {#decoration}

`fusion_magnify_auto()` 与 `fusion_magnify_manual()` 通过 `...` 共享完全相同的一组具名装饰参数：

| 参数 | 默认值 | 作用说明 |
| --- | --- | --- |
| `connector` | `"interval"` | `"interval"` 将源区间与细节区间前沿连为多边形；`"border"` 绘制通向细节面板相邻边框的虚线包络 |
| `highlight` | `TRUE` | 在总览骨架上直接高亮请求的源区间范围 |
| `fill`、`alpha` | `"#187B77"`、`0.12` | 半透明放大锥体与总览高亮区的填充色与透明度 |
| `colour`、`linewidth` | `"#187B77"`、`0.4` | 边框描边颜色与线宽（mm） |
| `linetype` | `NULL` | `"interval"` 默认 `solid`、`"border"` 默认 `dashed`，也可传入任意 grid 线型（如 `"dotted"`、`"longdash"`） |
| `id` | `NULL` | 可选的唯一图层 ID，便于在 `export_ggchord_layout()` 中定位 |

使用 `"interval"` 连接方式时有一个重要几何提醒：若把两张水平 `coord_collinear()` 面板**左右并排**放在两列布局中，两者的匹配区间处于同一水平中线上，多边形面积会退化为零！应将水平共线性视图改为上下堆叠（`ncol = 1`），或切换为 `connector = "border"`，让放大包络干净地向细节面板边框张开。


## 在 `region` 中选择重复实例或分面面板 {#selectors}

当总览面板中出现同一登录号的多个副本——例如桑基图上下两排、同一基因组的两个局部窗口或不同分面子图——仅靠三列 `region`（`seq_id`、`start`、`end`）无法唯一锁定要放大的副本。`ggchord_magnify_spec()` 在 `region` 中原生支持四列可选消歧选择器：

| 可选列 | 支持模式 | 作用说明 |
| --- | --- | --- |
| `from_instance` | Auto 与 Manual | 选中总览面板上的精确展示实例（如 `"left:OQ646790.1"`） |
| `to_instance` | Auto 与 Manual | 为 Auto 派生窗口命名，或在 Manual 中选中目标端实例 |
| `from_facet` | 仅 Manual | 具名单值列表构成的列表列，指定源分面面板 |
| `to_facet` | 仅 Manual | 具名单值列表构成的列表列，指定目标分面面板 |

留意 `from_facet` 与 `to_facet` 仅在 **Manual 模式**下可用：`fusion_magnify_auto()` 要求总览图未分面（`FacetNull`），以保证派生细节完全无歧义。此外，`region` 中若出现完全相同的 `(seq_id, start, end)` 且未用实例选择器区分，会立即报错（`duplicate region declarations require distinct instance selectors`），防止同一高亮多边形静默叠画两次。

## 对比 `connector = "interval"` 与 `connector = "border"` {#connectors}

可根据面板几何与画面简洁度选择连接风格：
- **`"interval"`（默认）**：计算两侧精确的物理骨架前沿（`ggchord_fusion_front()`），连成一个闭合的半透明多边形。当细节面板的显示轴方向与总览相反时，`ggchord_render_zoom()` 会检查端点配对总距离并自动解开扭转——因为放大指示框描的是**区域轮廓**，而不是反向比对关系！
- **`"border"`**：把连往同一对目标分面的所有源高亮合并成一组，仅从最外侧源端点向细节面板相邻边框引出两条利落的包络虚线。只要存在**多个非连续区间**同时汇入一张细节图、`expand` 大幅外扩超过高亮范围，或两张水平共线性图左右并排（此时 `"interval"` 面积为零），都应优先选择 `"border"`。

设置 `highlight = FALSE` 可以保留外部连接包络同时隐藏骨架上的半透明高亮带——当骨架上已经密布细小基因箭头或 SNP 标记、不希望被半透明色块遮淡时非常实用。

## `fusion_magnify_auto()` 保留的溯源元数据 {#provenance}

每个放大声明都会在 `export_ggchord_layout(comp, stages = "geometry")$geometry$zoom_regions` 中导出一行完整元数据。除 `seq_id`、`start` 与 `end` 外，Auto 模式还会记录 `detail_start`、`detail_end`、`detail_local_start`、`detail_local_end`、`source_origin`、`expand`、`requested_level`、`effective_level`、`level_reason`、`window_status`、`omitted_layers`、`omitted_layout` 以及 `statistic_inheritance`（Feature 细节为 `"source_domain"`，Residue 细节为 `"not_applicable"`）。通过脚本直接检查这张表，就能确认每一项被移除的圆环装饰或被截断的外扩边距都是显式可控且有据可查的，而非静默丢数据。


## 在 Auto、独立 Manual 与 `+` 图层模式间快速选型 {#decision}

选择与当前图形结构最契合且负担最轻的放大模式：

| 放大模式 | 最适合的场景 | 核心权衡 |
| --- | --- | --- |
| `fusion_magnify_auto(overview, region)` | 细节视图与未分面总览展示完全相同的图层 | 零重复绘图代码；不能凭空塞入全新数据源图层，适合样式与标题微调 |
| `fusion_magnify_manual(overview, detail, region)` | 细节面板需要引入新注释、酶切位点或截然不同视觉编码的双图放大 | 两张图完全自由可控；需自行保证细节窗口完整包含相同源区间 |
| `+ fusion_magnify_manual(from = ..., to = ..., region = ...)` | 三面板及以上的复杂组合（如同一根对象内的 `D -> E` 与 `E -> F`） | 可与 `layout_fusion()` 和根级 `geom_link_ribbon()` 无缝协同 |

避免针对同一个放大窗口同时叠加 Auto 派生与手工重复绘制的 `geom_link_ribbon()` 指示带：应交由正式的 Magnify 声明统一接管高亮框与引导线几何，这样 `export_ggchord_layout()` 才能在 `geometry$zoom_regions` 中干净准确地记录每一次缩放。

## 在密集放大区域保持生物学可读性 {#clarity}

当单个放大窗口内落入大量相邻基因时，切忌为了塞进所有文字而在总览图上把箭头压扁或把字号缩到难以辨认。应让总览图保持克制简洁——只展现宏观结构色块与半透明放大高亮框——把具体的基因产物名、结构域标记或位点针脚集中放进放大后的细节面板中。总览负责交代全局上下文，细节负责呈现精细证据，这种清晰分工正是 `fusion_magnify_auto()` 与 `fusion_magnify_manual()` 赋予比较基因组图形的最大可读性提升。
