`ggchord_fusion()` 中的每一条跨面板连接，都是在目标叶子面板的**已注册来源映射**中解析端点，而不是依赖画布屏幕像素坐标。这保证了即便你更换坐标系、缩放画布尺寸或把某一面板截取成染色体的局部窗口，每条连带边缘与地标曲线依然严丝合缝地锚定在真实的生物学位置（`1..L`）上。本课同时覆盖两类桥接几何——单位点连线（`geom_link_line()`）与区间连带（`geom_link_ribbon()`）——并系统讲解同一序列重复出现时必须使用的消歧选择器。

## 使用 `geom_link_line()` 连接跨面板单一位点 {#endpoints}

当观测记录是单个位点——例如 SNP、限制性酶切位点、转录起始位点或催化残基——时，应在 `ggchord_fusion()` 根对象上使用 `geom_link_line()`，并在第一端映射 `seq_id`、`pos`、`panel_path`，在第二端映射 `seq_id2`、`pos2`、`panel_path2`。下例中，左侧 `ring` 用 `coord_circular()` 绘制 `Plasmid`（100 bp），右侧 `row` 用竖向 `coord_collinear(axis = "y")` 绘制 `Locus`（80 bp），三条曲线把 `Plasmid` 上的 `(20, 45, 72)` 精确连往 `Locus` 上的 `(15, 42, 68)`。

{{example:fusion-point-links}}

由于输入数据表完整保留了查询端（`seq_id`、`pos`、`panel_path`）与目标端（`seq_id2`、`pos2`、`panel_path2`）全部原始字段，渲染出的任意一条曲线都可以反向追溯到唯一源行。`geom_link_line()` 默认使用沿两侧骨架外法线方向伸出的三次贝塞尔曲线（`route = "curve"`）；传入 `route = "straight"` 则改为直线段。调整 `curvature` 会按两端点物理毫米欧氏距离等比缩放控制柄长度。

## 在位点连线与区间连带之间做出正确选择 {#point}

应当让跨面板几何严格匹配证据表的真实结构，而不要静默地把区间塌缩成点：

| 几何层 | 必填端点角色 | 保留的科学信息 | 典型应用场景 |
| --- | --- | --- | --- |
| `geom_link_line()` | `seq_id`、`pos`、`panel_path`、`seq_id2`、`pos2`、`panel_path2` | 精确单位点位置（`1..L`） | SNP、酶切位点、启动子 TSS、活性中心残基 |
| `geom_link_ribbon()` | `seq_id`、`start`、`end`、`panel_path`、`seq_id2`、`start2`、`end2`、`panel_path2` | 精确区间跨度与链方向顺序 | BLAST HSP、共线性区块、放大桥接、结构域匹配 |

两个图层都会拒绝不符合规范模式的未定义角色，并只接受标量 `fixed` 样式或受支持的映射美学（连带支持 `fill`；两者均支持 `colour`、`alpha`、`linewidth`、`linetype`）。在 `geom_link_ribbon()` 中，映射 `strand` 与 `strand2` 会翻转 `"-"` 链的端点顺序，使反向比对如实呈现出扭转交叉，而不会隐藏方向信息。如果确实为了简化视觉而手工计算了区间中点来画连线，务必在分析脚本与图注中显式说明这一变换，以免读者将中点误认为实测单碱基事件。

## 使用 `instance_id` 消除重复序列的端点歧义 {#instances}

像 `"B"` 这样光秃秃的登录号，在每条序列只出现一次的弦图中是唯一的；但在桑基双列图（`coord_sankey()`）、分面对比图，或展示同一序列多个窗口的视图中，它却是**有歧义的**。若不指明要把连带接到哪个 `B` 副本上就强行连接 `"chord"` 与 `"sankey"`，系统会立即抛出清晰的歧义错误并列出所有匹配候选。

要干净地消除歧义，需映射 `instance_id` 或 `instance_id2` 指定目标面板中注册的精确展示实例名。在 `coord_sankey()` 内部，查询端列始终保留 `"left:"` 前缀，目标端列始终保留 `"right:"` 前缀——**即使 `axis = "x"` 把两列排成了上下水平布局也是如此**！下例中，设置 `instance_id2 = "right:B"` 让红色桥梁精确地从弦图中唯一的 `B` 副本连往桑基图下排的目标端 `B` 副本。

{{example:fusion-instance-links}}

同一套选择器机制通用于所有多实例布局：

| 选择器角色 | 消除的歧义类型 | 取值格式 |
| --- | --- | --- |
| `instance_id` / `instance_id2` | 同一 `seq_id` 的多个窗口或桑基双列副本 | 与展示实例名匹配的字符向量（如 `"right:B"`、`"A_win"`） |
| `facet` / `facet2` | 分面子图中跨分面重复出现的同一 `seq_id` | 具名单值列表构成的列表列（如 `list(group = "T1")`） |
| `ring_id` / `ring_id2` | 多环圆图中位于不同环带上的同一序列 | 该环带注册的字符环 ID |

组合 `coord_sankey()`、`layout_sequences(windows = ...)` 或多环图时，务必显式核对实例名称。想查看所有候选标签时，只需先省略选择器运行一次读取错误中列出的候选清单，或调用 `export_ggchord_layout()` 直接查询。

## 端点约束与构建前校验规则 {#validation}

在绘制任何一条贝塞尔曲线之前，`ggchord_fusion_endpoint()` 都会逐行校验：`start`、`end`（或 `pos`）必须是有限的正一基整数；整个目标区间必须严格落在该面板的**可见**窗口内（`origin .. visible_end`）；源端与目标端若携带相互冲突的 `reference_namespace` 或 `reference_length` 属性会立即中止构建；如果显式指向了没有单轴来源映射的面板（如普通笛卡尔 `ggplot2` 图或 `coord_dotplot()`），也会直接报错并说明原因。根级连接严禁省略 `panel_path`，从而杜绝误匹配到某张碰巧包含同名登录号的其他面板。

对于 `coord_grid()` 面板，区间桥接必须在单个携带真实来源的序列行内，以连续的正向或反向顺序完整保留所有列（包括内部缺口）。缺少 `source_data` 的片段比对不能直接接收源坐标桥接，须先通过 `as_ggchord_alignment(..., source_data = ...)` 注册真实来源坐标。


## 曲线几何与端点法向量的计算机制 {#normals}

每一条跨面板连接都会通过 `ggchord_fusion_front()` 把真实生物学端点投影到目标设备的物理毫米坐标中，同时记录锚点位置 `(x, y)` 以及垂直于序列骨架的单位法向量 `(normal_x, normal_y)`。对于 `geom_link_ribbon()`，Fusion 会在每个区间前沿上均匀采样 40 个点（`seq(boundary[1], boundary[2], length.out = 40)`），确保连带端部严丝合缝地贴合圆环或弦图弧面，而不是用僵直的弦线切过圆弧内部。

当两张面板呈近似切向相对摆放时，中心指向法向量容易出现符号抖动并制造出多余的 S 形急弯。为此，`ggchord_fusion_path()` 会检查两端法向量的相对朝向：一旦发现两柄朝相反横向推挤且逼近角偏切向（`min(facing) < 0.15`），就会翻转较弱一端的法向量以生成连贯自然的弧拱，且绝不移动任何真实生物学端点。遇到高密度连线需要降低墨水量时，可设置 `curvature = 0` 或在 `geom_link_line()` 中改用 `route = "straight"` 绘制利落直线。

## 读懂端点歧义与常见定位报错 {#ambiguity-errors}

一旦跨面板桥接解析失败，`ggchord_resolve_panel_interval()` 会打印形如 `panel_path instance "id" seq_id [origin, visible_end] (PANEL=..., ...)` 的候选诊断标签。以下是最常遇到的五类报错及直接修复方法：

| 报错关键词 | 问题根源 | 精确修复方式 |
| --- | --- | --- |
| `ambiguous endpoint for source '...'` | 同一 `seq_id` 同时出现在桑基双列、多窗口、多分面或多环上 | 映射 `instance_id` / `instance_id2`（如 `"right:B"`）、`facet` / `facet2` 或 `ring_id` / `ring_id2` |
| `no fully visible matching endpoint` | 请求的 `start..end` 超出目标面板当前可见窗口，或 `seq_id` 拼写不一致 | 放宽目标窗口范围，或显式裁剪桥接表并在脚本中记录裁剪说明 |
| `unknown leaf panel '...'` | `panel_path` 拼错，或误指到了中间层嵌套 `ggchord_fusion()` 容器 | 严格匹配 `names(panels)`，或改用列表列 `list(c("parent", "child"))` 直指叶子面板 |
| `Dotplot requires a separate dual-axis endpoint contract` | 试图把根级连带直接锚定到 `coord_dotplot()` 面板上 | 改用 `map_ggchord_position(..., axis = "x" / "y")` 分别查询点阵图双轴坐标 |
| `conflicting reference_namespace / reference_length` | 两张面板对同一 `seq_id` 声明了不一致的总长度或命名空间 | 确保所有面板共用同一份权威序列元数据表，不擅自截断 `length` 字段 |

在同一个脚本中让所有面板共享同一张规范序列元数据表，可以从源头上消灭长度冲突；而把输入表的 `nrow(bridge)` 与导出 `geometry` 中的连接记录数核对一遍，就能确信没有任何一条关系被静默丢弃。当连带映射了 `strand` 或 `strand2` 且包含 `"-"` 时，请留意 `ggchord_fusion_endpoint()` 会按生物学方向交换 `(start, end)`，让每一条反向同源匹配在跨面板连带中都如实呈现出扭转交叉。


## 审计桥接覆盖率并保留源行可追溯身份 {#coverage}

当你在两张视图之间连接数十个 SNP、限制性酶切位点或保守共线性区块时，光靠肉眼扫视无法保证每一条输入记录都完整画上了最终画布。此时应调用 `export_ggchord_layout(comp, stages = c("source", "geometry"))` 核对精确行对应关系：每条根级 `geom_link_ribbon()` 或 `geom_link_line()` 都会在导出表中同时保留原始 `source_row`、解析后的 `from_instance` 与 `to_instance`、分面键值以及实测毫米路径坐标。将导出行数与输入数据框行数逐一比对，即可在发表前拦截意外过滤、缺失登录号或非预期重复。
