复杂的发表级图形很少像单层规整网格那样简单。很多时候，上半部分需要把两张相关的总览图编成一组并共享局部图例，而下半部分则放置横跨全宽的共线性对比图或放大后的序列比对面板。由于 `ggchord_fusion()` 允许在 `panels` 列表中直接嵌套另一个 `ggchord_fusion()` 对象，你可以构建模块化的多级面板树，而不必硬拼一张庞大的单一坐标矩阵。

## 构建嵌套组合树 {#tree}

创建嵌套布局与创建扁平布局完全一致：先组装并单独检查子组合（`upper`），确认无误后再把它与兄弟叶子面板（`lower`）一起放进外层 `ggchord_fusion()`。下例中，`upper` 用 `guides = "keep"` 将 `"arc"`（`coord_chord()`）与 `"spoke"`（`coord_spokes()`）组合在一起，锁定其局部图例边界；外层组合把 `upper` 叠放在 `"lower"`（`coord_collinear()`）上方，并用一条红色根级连带从 `c("upper", "arc")` 精准连往 `"lower"`。

{{example:fusion-nested-tree}}

务必留意 `tibble()` 中的**列表列**写法 `panel_path = list(c("upper", "arc"))`。在 `ggchord_fusion()` 内部，面板路径是从根到叶的字符向量。把 `"upper/arc"` 当成单个字符串传入并**不会**按 `"/"` 拆分——内部会用 URL 编码转义 `/`（编码为 `%2F`，`%` 编码为 `%25`），以确保自身含有斜杠的合法面板名不会与嵌套层级分隔符冲突！因此在映射 `panel_path` / `panel_path2` 或调用 `export_ggchord_layout()` 时，多级路径一律要用列表列中的字符向量表示。

## 图例边界如何沿树形结构传播 {#guides-tree}

嵌套组合直观展示了 `guides = "auto"` 与 `guides = "keep"` 的本质区别：

| 子组合 `guides` 设置 | 外层父 Fusion 的行为 | 最终视觉结果 |
| --- | --- | --- |
| `"auto"` | 继续递归进入子树，把符合条件的叶子图例收集至外层父级 | 图例统一收敛到外层画布边缘 |
| `"keep"` | 在子组合边界停止递归（`reason = "nested_keep"`） | 子组合保留自己的局部图例；外层只收集兄弟面板 |
| `"collect"` | 嵌套进父级后等效于 `"auto"`（由外层父级承担收集边界） | 除非子组合显式设 `"keep"`，否则会被外层统一吸收 |

在上图中，给 `upper` 设置 `guides = "keep"` 阻止了外层根把 `"arc"` 与 `"spoke"` 旁边的两个图例抽走。如果将 `upper` 改为 `guides = "auto"`，外层根在开启 `guides = "collect"` 时就会把它们合并到顶层单一图例框中。

## 跨层级桥接与 `fusion_magnify_manual()` {#cross-level}

根级 `geom_link_ribbon()` 与 `geom_link_line()` 可以连接面板树中任意位置的**两张叶子视图**——可以是不同子树里的两张子面板（`c("left", "chord")` → `c("right", "sankey")`），也可以是根级叶子连往嵌套叶子（`"lower"` → `c("upper", "arc")`），或是连往多环圆图。连接端点绝不能指向中间的 `ggchord_fusion()` 容器本身，因为只有叶子视图才注册了生物学来源坐标。

对于 `fusion_magnify_auto()`，约束则刻意更严格：`from` 必须是当前组合下的**直接**未分面序列路径叶子或已注册字符叶子（`length(from) == 1L`），而 `to` 必须是同级新增的直接子面板 ID。只要你的总览面板位于某个嵌套子树内部，请改用 `fusion_magnify_manual(from = c("upper", "arc"), to = "detail", region = ...)` 并显式提供准备好的细节叶子图。

## 嵌套树中的图层作用域与导出路径 {#scoping}

嵌套组合同样保留了跨面板 `scale_for()` 与布局导出的无歧义寻址。构造目标表时，在列表列 `panel_path` 中填入精确路径向量（如 `list(c("upper", "arc"), "lower")`）并配对 `layer_id`。每个嵌套子组合都会保留自身的 `render_events`、`composition_background` 与纸张填充色，父级会按精确的 z 顺序把它们展平在根级连接桥下方，使跨层级连带干净地掠过子面板边界，而不会被子组合的象牙白背景遮盖。

当某个嵌套子面板在 `diagnose_ggchord()` 或 `export_ggchord_layout()` 中发生错误时，诊断记录会完整报告其路径向量（如 `c("upper", "arc")`）与出错的 `layer_id`，而其他健康的兄弟面板仍会正常完成并导出各自的阶段表。

## 组织深层嵌套树的实用建议 {#guidelines}

建议把嵌套层级保持在较浅范围内——通常**两层**最理想（外层页面框架包裹一到两个分组子组合）。层级过深会让相对尺寸更难权衡，因为每一层嵌套的 `gap` 与 `plot.margin` 都会先从自己的子画布中扣除空间，叶子面板再在剩余区域内排版文字。始终使用语义清晰的名字命名子树（如 `"overviews"`、`"cluster_row"`、`"sequence_zoom"`），避免依赖自动生成的 `"view-1"`；并在把子树插进外层之前，先按它大约的最终物理尺寸（如 `width = 8, height = 3.5` 英寸）单独预览一次。


## 嵌套展平过程中的背景分层与绘制 z 顺序 {#flattening}

当外层父组合渲染一个嵌套的 `ggchord_fusion()` 子对象时，它并不是把子图压成一张死板的位图贴进去。相反，`ggchord_build_fusion_core()` 会调用 `ggchord_build_fusion(spec$plot, child_error, nested = TRUE)`，获取在子视口精确物理毫米尺寸下构建出的 `render_events`、`connection_grobs` 与 `overlay_grobs`。随后父级把所有导出边界平移子视口的 `(offset_x, offset_y)` 偏移量，核查路径冲突（`nested panel path collision`），再按三个严格层级堆叠整幅图形：

1. **组合与子面板背景层**（标记为 `composition_background = TRUE` 的象牙白底纸与面板底色），垫在最底层，确保任何子容器背景都绝不会遮挡上层桥接连带。
2. **子面板前景层**（序列骨架、基因箭头、坐标轴、标签以及子树内部自身的局部连带）。
3. **根级跨面板桥接与放大覆盖层**，干净地悬浮在最顶层并顺畅掠过子面板边界。

正因为每个子面板在最终 PDF 或 SVG 中都完整保留了原生矢量图元，无论嵌套两层还是三层，文字与箭头始终保持刀锋般锐利。

## 面板 ID 含有特殊字符时的路径转义机制 {#escaping}

由于内部扁平索引键使用 `"/"` 拼接嵌套路径层级，`ggchord_fusion_path_key()` 会自动将字面量 `"%"` 转义为 `"%25"`、将 `"/"` 转义为 `"%2F"`，而 `ggchord_fusion_path_ids()` 则通过 `utils::URLdecode()` 精确还原。日常使用中几乎无需手工接触编码后的字符串——只需在列表列里直接传递普通 R 字符向量（如 `c("group_A", "strain/1")` 或 `panel_path = list(c("group_A", "strain/1"))`），哪怕面板名本身源自带斜杠的菌株编号，也不会与嵌套树分隔符混淆。

## 何时嵌套组合，何时保持扁平 `layout_fusion_grid()` {#nest-vs-flat}

嵌套能优雅解决分组问题，但只要扁平布局够用就尽量保持简单：

| 实际需求 | 推荐嵌套 `ggchord_fusion()` | 推荐扁平 `layout_fusion_grid()` |
| --- | --- | --- |
| 某两张子面板需要**独立**的 `guides = "keep"` 局部图例边界 | 推荐——嵌套天然隔离作用域 | 不便——根级 `guides` 作用于全体面板 |
| 在多幅论文图中复用同一个已调试好的双面板对比模块 | 推荐——直接把对象塞进 `panels` | 繁琐——需要拆开面板并重写整个网格矩阵 |
| 所有面板处于同一张规整行列蓝图内互相连接 | 多余的封装层级 | 推荐——`panel_path = "a"` 更直观，边距损耗更少 |
| 需要对总览面板调用 `fusion_magnify_auto()` | 避免嵌套总览（`from` 须为直接叶子） | 推荐——直接叶子可无缝自动派生 |

尤其要留意最后一行：如果某张总览面板打算使用 `fusion_magnify_auto()`，最好把它保留在外层直接叶子位置，不要先包进子 `ggchord_fusion()`；若确实已经放进子树内，请改用 `fusion_magnify_manual()` 完成跨层级放大配对。


## 为嵌套面板编写模块化 R 辅助函数 {#modular-helpers}

当多面板脚本超过三四张视图后，把每棵子树封装进清晰的辅助函数可以消除重复主题代码，并保持跨图形面板命名一致。每个辅助函数都应返回带显式 `guides` 策略和合理 `layout_fusion_grid()` 比例的 `ggchord_fusion()` 子对象，先用 `view_ggchord()` 单独检验其视觉效果，最后再在一段简明易读的顶层组装代码里统一挂载根级跨面板连带与外层标题。这种模块化结构也让审稿返修变得轻松自如：当审稿人要求把弦图总览换成辐条图时，只需修改单个子树辅助函数，完全不会波及无关面板或标度定义。

在可复现分析脚本中，建议在每张跨面板桥接表旁同步注明对应的嵌套 `panel_path` 列表结构，方便日后自己或合作者一眼追溯每条连线究竟落到了哪张叶子面板上。在脚本开头集中维护一份权威的序列配色表与展示顺序向量，也能确保多棵嵌套子树乃至整套补充材料附图都始终保持统一的视觉语言。
