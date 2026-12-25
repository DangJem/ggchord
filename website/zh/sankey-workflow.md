当桑基双列图从教学小表走向可复现的科研管线时，四个工程主题便串联成了完整闭环：**用 `scale_for()` 隔离多套并存标度**、**选用协调的 `theme_ggchord_*()` 主题预设**、**直接读入真实 GFF3/BLAST 并结合 `facet_wrap()` 分面**，以及**在导出前用 `measure_ggchord_layout()`、`diagnose_ggchord()` 与 `map_ggchord_position()` 程序化审计物理几何**。

## 用 `scale_for()` 干净隔离三套并存标度 {#scoped-scales}

真实桑基图经常在同一张表达式里同时编码流带连续一致性（`id = "hits"`）、CDS 箭头离散 `+`/`-` 链（`id = "genes"`）与外挂定量深度柱条（`track = "depth"`）。将每条标度包进 **`scale_for()`** 即可彻底杜绝全局 `fill` 与 `y` 冲突：

{{example:sankey-scoped-scales}}

记牢贯穿 `ggchord` 的标度优先级规则：**适用的局部 `scale_for()` 永远优先于用户全局 `scale_*()`，两者均优先于内置预设与自动推断默认标度**。这里 `scale_for(scale_fill_strand(...), layers = "genes")` 严格作用于 `"genes"`，而 `scale_for(scale_y_continuous("Depth", limits = c(0, 10)), tracks = "depth")` 仅锁定深度柱状轨带而毫不波及主标尺刻度！

## 对比 `theme_ggchord_minimal()`、`publication()` 与 `dark()` {#themes}

主题**只改变非数据外观**——画布底色、字体排版、图例留白与刻度线条——绝不改动任何基因组坐标或流带多边形：

{{example:sankey-themes-compare}}

按目标传播媒介选用预设：

- **`theme_ggchord_minimal()`（左图）：** 去除多余外框装饰，最适合分析笔记、演示嵌入及 `ggchord_fusion()` 多面板拼图。
- **`theme_ggchord_publication()`（中图）：** 字体克制、留白均衡，专为期刊 PDF 与 SVG 投稿打磨（`case-sankey.R` 正是以它为基底，仅补充 `#FFFCF5` 暖纸底色与底部纵向图例盒）。
- **`theme_ggchord_dark()`（右图）：** 深石板灰背景适合深色模式大会报告；别忘了显式把黑色骨架调亮为 `colour = "grey85"`，保证线条在深底上清晰锐利。

## 直接从真实 GFF3 与 BLAST 文件构建桑基图 {#from-files}

日常分析流程中，请直接通过 **`read_gff3()`** 与 **`read_blast()`** 读入原始注释与比对文件，而非手工拼接表格：

{{example:sankey-from-files}}

务必由完整分子长度构建 `seqs`（`read_fasta()` 或显式 `data.frame(seq_id, length)`），确保标尺忠实反映整条基因组而非只画到最远一次命中；并把 `dplyr::filter()` 阈值（`identity_pct >= 80`、CDS 长度 `>= 1200`）白纸黑字留在脚本里，方便审稿人透明复现。

## 用 `facet_wrap()` 并排拆解不同一致性层级 {#facets}

当强保守核心模块（`>= 90%` 一致性）与较弱远缘匹配（`< 90%`）挤满同一条走廊时，**`facet_wrap(~tier, ncol = 2)`** 可以把连接优雅拆进共享同一四基因组骨架的两个并排面板里：

{{example:sankey-facets}}

务必把分面变量（`tier`）**仅**放在 `hits` 表中（绝不放入 `seqs`），使每个分面都完整保留全部四条基因组；同时让 `scale_fill_identity_pct()` 全局锁死 `[0, 100]` 范围，确保两幅图的颜色含义严格可比！

## 测量、诊断并理解 `map_ggchord_position()` 的双列镜像返回 {#diagnose}

调用 **`measure_ggchord_layout()`**、**`diagnose_ggchord()`** 与 **`map_ggchord_position()`**，可在完全一致的目标导出尺寸（`160 × 130 mm` PDF）上验证物理几何：

{{example:sankey-diagnose-query}}

仔细看上方实际打印结果——它揭示了一项每位自动化脚本作者都必须了解的**桑基图独有行为**：

1. **`map_ggchord_position()` 必须传入 `source_seq_id` 与 `source_position`：** 传入 `seq_id`/`pos` 会被直接拦截报错。
2. **每个源坐标都会返回*两行*展示位置（镜像双列各一）：** 查询 `A 30` 与 `B 40`（输入 `2` 行）会得到 **`4` 行输出**——`A 30` 同时出现在 `x = 0.310`（左侧查询列）*与* `x = 0.579`（右侧目标列），两者纵坐标 `y = 0.825` 完全一致！这忠实反映了画面上真实的双列镜像位置。
3. **成功映射返回 `status = "available"`：** 把坐标交给下游叠加层或质检断言前，先确认 `nrow(diag$issues) == 0` 与 `status == "available"`（并非 `"ok"`）。

## 桑基图端到端生产检查表 {#workflow-checklist}

| 阶段 | 推荐函数 | 必查要点 |
| --- | --- | --- |
| 1. 读取与过滤 | `read_gff3()`、`read_blast()`、`dplyr::filter()` | `seqs` 填完整分子长度；阈值显式写入脚本 |
| 2. 定向与间距 | `layout_sequences(gap, group_gap)` + `coord_sankey(column_gap)` | `orientation` 用命名向量；按面板宽设 `column_gap`；无 `segment_gap` |
| 3. 路由与注释 | `geom_link_ribbon(route = "curve", avoid = "smooth")` | 按列用 `"left:"`/`"right:"`；禁用 `route = "shared"` |
| 4. 标度与标签 | `scale_for()`、`coord_sankey(fit = "labels", clip = "off")` | 左翼 `side = "negative", hjust = 1`；右翼 `"positive", hjust = 0` |
| 5. 诊断与导出 | `measure_ggchord_layout()`、`diagnose_ggchord()`、`ggsave()` | `issues = 0`；每个源坐标预期返回 2 行镜像位置；尺寸一致 |

## 常见工作流报错排查 {#workflow-troubleshoot}

- **`map_ggchord_position()` 返回行数恰好翻倍：** 在 `coord_sankey()` 中每条序列都镜像出现两次——同一源坐标同时精确映射至左侧查询列与右侧目标列！
- **自动化断言 `status == "ok"` 失败：** 实际返回值是 **`status == "available"`**。
- **报错 `Discrete value supplied to continuous scale`：** 用 `scale_for(..., layers = ...)` 隔离 `hits` 与 `genes` 标度，用 `layers = NULL, tracks = "<id>"` 隔离轨带标度。
- **深色主题下黑色骨架隐身：** 使用 `theme_ggchord_dark()` 时请在 `geom_seq_arrow()` 上显式设 `colour = "grey85"`。
- **某个分面漏掉了一整条基因组：** 确保分面列仅置于 `hits` 表中而不要放在 `seqs` 表里。

## 为桑基双列图构建色盲友好且耐黑白打印的配色层级 {#accessibility}

由于桑基图经常同时叠加连续一致性流带（`scale_fill_identity_pct()`）、离散正负链箭头（`scale_fill_strand()`）与序列骨架色（`scale_colour_sequence()`），请严格维持**三层墨迹预算**：主同源流带采用感知均匀的蓝-绿-黄渐进色标并控制中等透明度（`alpha = 0.45–0.55`）；结构骨架选用沉稳中性深灰（`"grey30"`）或低饱和度谱系色；细边框、刻度与折线引线（`segment_linewidth = 0.18–0.28`）全部轻淡退后。最后同时在全彩与快速灰度预览下扫一眼成图，就能立刻确认明暗对比度在黑白印刷版中同样清晰可辨。

## 识别桑基双列图的基因组数量舒适区与切换时机 {#density-limit}

每种几何投影都有诚实的承载上限。**`coord_sankey()` 的黄金区间是 `2` 至 `5` 条基因组**（或像 `case-sankey.R` 那样 `4` 条基因组配 `<= 25` 条核心比对），此时镜像双列修长挺拔、S 曲线舒展流畅、两翼 CDS 名称清晰易读。增至 **`6` 至 `8` 条基因组**时，建议启用 `bundle_ggchord_links()` 或用 `facet_wrap(~tier)` 拆分强弱连接。一旦超过 **`8` 条基因组**且呈现密集全对全网络，请果断改用 **`coord_chord()`**（利用整个圆内空间而不必将每条分子重复画两份）或紧凑的 **`coord_dotplot()`** 矩阵总览！

## 把常用桑基报告封装成团队可复用的轻量辅助函数 {#reusable-helper}

如果课题组每周都要批量生成风格统一的噬菌体或质粒镜像比较图，不妨把公共 `ggchord()` 图层栈封装为一个接收 `(seqs, hits, genes = NULL, column_gap = 55, axis = "y")` 的简短辅助函数，同时坚持把 `read_gff3()`、`read_blast()` 与 `dplyr::filter()` 过滤阈值留在函数*外部*。这样既让每位成员在脚本顶部清晰留痕真实的生物学筛选条件，又能稳定自动产出格式统一的出版级成图。

## 用 `measure_ggchord_layout()` 锁死预览与投稿导出尺寸 {#device-consistency}

始终牢记：**当你拖拽缩放 RStudio 预览窗时，所有物理参数（`column_gap`、`gap`、`thickness`、`offset`、`wrap` 与字号 `size`）都绝不会等比伸缩**。一旦敲定了期刊最终版面尺寸（例如双栏图 `160 × 130 mm` 或整页旗舰图 `12 × 16 in`），务必用**完全相同的宽高数值**运行 `measure_ggchord_layout()`、`diagnose_ggchord()` 与 `ggsave()`，把一切边缘裁切或标签擦碰彻底消灭在投稿校样之前！

## 在打乱的四至六基因组图上先跑一次 `suggest_sequence_layout()` {#sankey-auto-order}

在面对四到六条正反链混杂的病毒基因组、准备手写 `order` 与 `orientation` 之前，不妨先调用一次 **`suggest_sequence_layout(seqs, hits)`**，直接把返回的 `$order` 与命名 `$orientation` 传进 `layout_sequences()`。与 `coord_spokes()`、`coord_chord()` 完全一致，自动排序绝不会改动你的原始数据——它仅仅把强同源基因组排成紧邻位置、把反向链基因组一致翻转，从而瞬间解开中央走廊里缠成一团的交叉流带！

## 在 `facet_wrap()` 分面对比中守住三条科学诚信不变量 {#facet-honesty}

用 `facet_wrap(~tier, ncol = 2)` 并排对比 `Identity >= 90%` 与 `Identity < 90%` 时，务必核验三条细节：确认 `scale_fill_identity_pct()` 在左右两面板间统一锁死 `[0, 100]` 范围（绝不可按面板局部极值各自重新拉满对比度！）；确认分面列 `tier` 只存在于 `hits` 而不在 `seqs` 里，使两幅图都完整展示全部四条参考序列；并在图注中注明原始未拆分 HSP 总数，方便读者直观掌握两档命中各自占比。

在最终 `ggsave()` 脚本末尾简明记录使用的软件版本号、全部精确过滤阈值以及导出画布物理尺寸，就能确保每一张桑基双列图在数月后的审稿返修、不同操作系统与不同 R 版本环境下依然能够零猜测、一字不差地稳定复现。

按照这五个阶段顺序推进，即使面对复杂的多基因组比较分析，也能让整套桑基图工作流始终保持条理分明、透明可查，从容应对后续同行评审的各种修改要求。
