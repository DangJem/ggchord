当辐条图从几行教学小表走向真实的比较基因组学项目时，四个工程问题会接踵而来：**如何自动解开打乱的序列顺序**、**如何直接读取真实的 GFF3 与 BLAST 文件**、**如何用分面并排对比不同一致性层级**，以及**如何在投稿导出前以程序方式测量并校验每个碱基在画布上的真实位置**。本节把 `coord_spokes()` 上的这四根工程支柱一次性串成完整工作流。

## 用 `suggest_sequence_layout()` 自动解开杂乱交叉 {#auto-order}

一旦比较四条或更多病毒基因组，且它们在公共库里正反链混杂，仅靠肉眼试错调整顺序很快就会令人抓狂。调用 **`suggest_sequence_layout(seqs, hits)`** 会基于两两比对权重分析拓扑结构，直接返回推荐的 **`$order`** 与命名的 **`$orientation`** 向量，无缝塞进 `layout_sequences()`。下面将刻意打乱的四噬菌体星图与自动排布结果并排对比：

{{example:spokes-auto-order-compare}}

观察两幅图之间戏剧性的简洁度跃升：

- **左图（打乱的 `order` 与 `orientation`）：** `MT108731.1` 与 `MT118296.1` 之间宽阔的黄色同源带被迫绕行下方、横跨 `OR222515.1`，制造出两条巨大的交叉大环，一眼很难判断真正强保守的邻居是谁。
- **右图（`suggest_sequence_layout()`）：** 算法自动把 `MT108731.1` 与 `MT118296.1` 摆成右上象限的紧邻辐条，原本缠绕的大环瞬间收束成一条干净自明的弧形扇带！

请放心，`suggest_sequence_layout()` **绝不会修改你的输入表或删减任何连接**——它只计算纯粹用于展示层面的推荐排布（`order`、`orientation`）。正式定稿前依然建议人工审视一次结果：如果团队习惯把某株参考模式种固定摆在 12 点钟方向，只需显式传入 `reference = "MT108731.1"`，或将 `sug$order` 整体循环旋转即可。

## 直接从真实 GFF3 与 BLAST 文件构建辐条图 {#from-files}

日常生信分析面对的都是原始输出文件而非随包整理好的数据框。`ggchord` 提供了规范的格式读取器——**`read_gff3()`** 与 **`read_blast()`**——把真实坐标、特征类型和链证据直接解析为可供 `geom_gene()` 与 `geom_link_ribbon()` 消费的标准 S3 表：

{{example:spokes-from-files}}

留意这条读取链路的清晰与克制：

1. **显式声明完整序列长度：** 由 FASTA 索引（`read_fasta()` 或显式 `data.frame(seq_id, length)`）构造 `seqs`，确保每根标尺展现的是分子完整真实长度，而非仅截到最远一次 BLAST 命中或最后一个 CDS 注释。
2. **绘图前在 `dplyr` 中透明过滤：** 调用 `read_gff3(..., feature_types = "CDS") |> filter((end - start + 1) >= 1200)` 与 `read_blast(...) |> filter(identity_pct >= 80, (end - start + 1) >= 1000)`，把所有阈值白纸黑字留在脚本里，而不是藏在绘图函数内部。
3. **绘图绝不隐式执行比对或解析：** `ggchord` 不会在 `geom_*()` 里暗中运行 BLAST 或翻译蛋白；画面上呈现的每一个坐标都严格可溯源至 `extdata/tutorial/` 中的原始文件。

## 用 `facet_wrap()` 并排拆解不同一致性层级 {#facets}

当四基因组比较同时包含高度保守的共线性模块（`>= 90%` 一致性）与较早分化的微弱同源痕迹（`< 90%`）时，全部叠在一张星图里往往会让浅色连带被亮色带子盖住。由于 `coord_spokes()` 原生兼容标准 `ggplot2` 分面，只需加上 **`facet_wrap(~tier, ncol = 2)`**，就能在共享同一套四辐骨架的两个并排面板里分别审视两档连接：

{{example:spokes-facets}}

使用分面对比时记住两条实用准则：**锁定统一的色彩范围**（`scale_fill_identity_pct()` 固定 `[0, 100]` 标度，保证 `88%` 在左右两图中对应完全相同的绿色），并在紧凑小图网格里酌情加上 **`scale_seq_continuous(guide = "none")`** 以突出扇区拓扑结构。此外，请只在 `hits` 中携带分面列，不要把它塞进 `seqs`——这样每张分面都会完整保留全部四条参考辐条，空扇区与密集扇区的对比一目了然。

## 测量布局、排查冲突并反查真实画布坐标 {#diagnose}

若想搭建自动化质检脚本，或在交互式网页与标注管线中精确反查某个碱基在导出 PDF 上的物理位置，`ggchord` 公开了三个直接复用底层渲染布局引擎的检验函数：**`measure_ggchord_layout()`**、**`diagnose_ggchord()`** 与 **`map_ggchord_position()`**。

{{example:spokes-diagnose-query}}

务必核对上方输出验证过的两项精确接口约定：

1. **`map_ggchord_position()` 必须使用列名 `source_seq_id` 与 `source_position`：** 切勿传入 `seq_id` 或 `pos`；显式区分源列名能在存在裁剪窗口或重复 `instance_id` 副本时彻底消除歧义。
2. **成功映射返回的状态字符串是 `status = "available"`：** 结果表会返回对应 `160 × 130 mm` PDF 画布上的展示坐标 `x`、`y`，并标注 **`status = "available"`**（并非 `"ok"`）。将坐标交给下游叠加层或脚本断言前，先确认 `nrow(diag$issues)` 为 `0` 且 `status` 可用。

## 辐条图端到端生产检查表 {#workflow-checklist}

| 阶段 | 推荐函数 | 必查要点 |
| --- | --- | --- |
| 1. 读取与过滤 | `read_gff3()`、`read_blast()`、`dplyr::filter()` | `seqs` 填完整分子长度；阈值显式写在脚本中 |
| 2. 解缠排布 | `suggest_sequence_layout()` + `layout_sequences()` | `orientation` 用命名向量；移除 `gap`/`segment_gap` |
| 3. 路由与注释 | `geom_link_ribbon(route = "curve", avoid = "smooth")` | 正对 `180°` 辐条用 `"curve"`；配齐 `id` 与 `feature_id` |
| 4. 标度与标签 | `scale_for()`、`coord_spokes(fit = "labels", clip = "off")` | 确认无图例合并；核查翻转辐条的 `anchor = "end"` |
| 5. 诊断与导出 | `measure_ggchord_layout()`、`diagnose_ggchord()`、`ggsave()` | `issues = 0`；`status == "available"`；测量与导出尺寸一致 |

## 常见工作流报错排查 {#workflow-troubleshoot}

- **`map_ggchord_position()` 提示缺少列：** 将查询表列名改为 **`source_seq_id`** 与 **`source_position`**。
- **自动化脚本断言 `status == "ok"` 失败：** 实际状态值为 **`status == "available"`**，这是 `map_ggchord_position()` 的真实返回值。
- **分面面板中某条辐条消失或位置偏移：** 确保分面变量 `tier` 只放在 `hits` 中而不放在 `seqs` 中，使所有分面完整共享四条参考骨架。
- **`suggest_sequence_layout()` 排在 12 点钟的不是你的焦点菌株：** 显式传入 `reference = "<your_focal_seq_id>"`，让排序围绕叙事主轴展开。

## 识别 `coord_spokes()` 的基因组数量舒适区与切换时机 {#density-limit}

任何一种几何投影都有它诚实的承载上限。在 `coord_spokes()` 上，**`2` 至 `6` 条基因组**是公认的黄金区间：每个扇区至少拥有 `60°` 宽阔夹角，连带舒展易追踪，正负链 CDS 箭头在两侧从容分道，长登录号也能舒适散落在画布外圈。当对象增至 **`7` 至 `10` 条基因组**时，单个扇区收窄到 `36°–51°`——此时建议启用 `facet_wrap(~tier)` 拆分强弱连接层级、通过 `guide_seq_axis(sequences = focal)` 只保留焦点轴刻度，且仅在小质粒过短时酌情改用 `length_mode = "equal"`。一旦超过 **`10` 条基因组**且存在密集全对全匹配，请果断切换至 **`coord_chord()`**（把整个圆内面积留给高密度连带）或 **`coord_collinear()`**（以堆叠横行清晰对齐基因顺序），切忌把十余条辐条硬塞进拥挤不堪的风车星图。

## 让导出尺寸与 `measure_ggchord_layout()` 严格一致以保障可复现 {#export-repro}

辐条图在 RStudio 预览窗里看着完美无瑕、导出投稿 PDF 却突然标签撞边，最常见的原因就是**预览尺寸与导出尺寸不一致**。所有物理尺寸——基因 `thickness`、轨带 `gap`、标签 `offset_along`、连带 `tip_length` 与文字 `size`——都不会随画布等比缩放，真正伸缩的只有元素之间的留白！因此，一旦确定了期刊目标栏宽（例如双栏图 `160 × 130 mm` 或整页旗舰图 `12 × 10.5 in`），务必用**完全相同的尺寸**调用 **`measure_ggchord_layout(p, width = 160, height = 130, units = "mm", device = "pdf")`** 与 **`ggsave(..., width = 160, height = 130, units = "mm")`**。只要 `diagnose_ggchord(m)$issues` 在该目标尺寸下报告 `0` 问题，导出的 PNG、PDF 与 SVG 成品就能精确一致到最后一毫米。

## 投稿导出前用 `diagnose_ggchord()` 把关隐蔽几何缺陷 {#diagnose-details}

仅凭肉眼扫视预览窗口，很难察觉在窄小 `30°` 斜角边缘上发生的轻微标签擦碰或几毫米的画布溢出。在测算好的布局对象 `m` 上调用 **`diagnose_ggchord(m)`**，会直接基于目标导出宽度、高度和设备（`pdf`、`png` 或 `svg`）执行程序化几何检查——系统排查标签碰撞、文本越界以及无效映射。建议把 **`nrow(diag$issues) == 0`** 设为投稿前的实用质检关卡：一旦 `diag$issues` 返回非空表，直接按表格给出的问题类型与涉及图层精准修复，而不要盲目把整张图的字号全部缩水。

## 将一次性辐条图脚本封装成团队可复用函数 {#reusable-helper}

如果课题组需要用统一视觉规范批量比较数十组噬菌体或质粒四元组，不妨把公共的 `ggchord()` 骨架封装进一个接收 `(seqs, hits, genes = NULL, start_angle = 25, inner_radius = 0.25)` 的轻量 R 辅助函数，而不是在项目文件夹里来回复制 `60` 行相似脚本。同时坚持把文件读取（`read_gff3()`、`read_blast()`）与筛选阈值留在绘图函数*外部*，这样既能让每位协作者清晰留痕真实的生物学过滤条件，又能稳定产出风格完全统一、可直接拼版投稿的辐条图。
