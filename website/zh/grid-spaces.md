多序列比对里的每一个非空位单元格，其实同时背负着**两套完全不同的坐标**：所有行共享的比对列号 **`column`**，以及该行自己不含空位的一基真实残基编号 **`pos`**。一旦序列内部出现插入缺失空位，混淆这两套坐标就会让高亮框或酶切标记悄悄移位！

## 跨越真实空位直观对比 `coord_space = "column"` 与 `"source"` {#compare-spaces}

细看序列 `Mut = "GGAA--CCATGCTAG"`，它的第 `5` 与第 `6` 列是两个比对空位。对比上下两张红青线框：上方 **`coord_space = "column"`**（`start = 3, end = 8`）直接锁死固定的六个比对列（`AA--CC`）；下方 **`coord_space = "source"`**（`start = 3, end = 6`）精确选取 `Mut` 自身真正的四个碱基 **`3..6`（`AACC`）**，并自动跨过内部空位把青绿框拉伸到第 `5–6` 空位之外的两端：

{{example:grid-column-vs-source}}

这种自动跨空位投影是 `ggchord` 最护航的设计之一：你可以直接把原始 GFF3 活性位点、UniProt 注释坐标或引物边界原样传给 `geom_feature(..., coord_space = "source")`，完全不必为上游每一个插入缺失手工加减列偏移。

## 用 `map_alignment_position()` 在源坐标与比对列之间精确换算 {#map-api}

在标注复杂的蛋白活性中心之前，调用 **`map_alignment_position(aln, pts, from = "source", to = "alignment")`** 即可批量审计含空位行在比对中的真实列号。看下方 `Ref` / `Mut` 真实输出：

{{example:grid-map-query}}

逐行读出这份精确结果：无空位的 `Ref` 第 `5` 位落在 `column = 5`（`T`）；而在含两格空位的 `Mut` 中，第 `4` 位在 `column = 4`（`A`），第 **`5`** 位直接跳过空位落到 **`column = 7`（`C`）**，第 `6` 位落在 **`column = 8`（`C`）**——每行均明确返回 `status = "available"`！

## 按生物学语义果断选择 `column` 或 `source` 坐标空间 {#when-which}

| 注释来源 | 推荐 `coord_space` | 选择理由 |
| --- | --- | --- |
| 共有保守基序（如 `HPGGPAILDQVE`） | `"column"` | 反映全体比对序列共享的同源列区间 |
| 逐列保守度、占用率或 logo 高度 | `"column"` | 天然按纵向比对列计算定义 |
| 某条参考蛋白上的 UniProt 活性残基号 | `"source"` | 无视上游空位，忠实保留文献报道的残基编号 |
| 某条 DNA 行上的测序引物或克隆酶切点 | `"source"` | 真实 DNA 坐标从不把空位短划线算作碱基 |
| 单条序列内部配对弧线 | `"column"` 或 `"source"` | 共有发夹用 `"column"`，特定分子精确配对用 `"source"` |

## 用 `alignment_cells()` 直接检查比对底层长表 {#cells-table}

调用 `alignment_cells(aln)` 会返回整洁的“一格一行”长表，内含 `row_id`、`column`、`seq_id`、`pos`、`is_gap`、`letter`、`alphabet` 与 `alignment_id`。只要某个注释框疑似偏了一列，筛选对应 `seq_id` 查看 `alignment_cells(aln)` 即可——空位格诚实标记为 `is_gap = TRUE` 与 `pos = NA`，偏移原因一目了然。

## 反向反查：从比对列号映射回各序列真实残基号 {#reverse-lookup}

当保守性扫描提示 `column = 352` 极其保守、你想追问“它对应晶体结构模板上的第几个氨基酸？”时，只需在 `map_alignment_position()` 中切换 `from = "alignment", to = "source"`。如果目标行在该列恰逢空位，返回结果会诚实给出 `pos = NA`，绝不瞎编相邻编号。

## 截取子窗口时警惕源坐标与列号偏移 {#slice-warning}

留意用 `substr(raw_aln$strings, 316, 335)` 裁剪出 `20` 列局部窗口时会发生什么：新构造的 `as_ggchord_alignment()` 会从局部 `column = 1..20`、`pos = 1..20` 重新起算！为了保证发表时的严格溯源，请在标题中明文标注原始列范围（如 `cols 316–335`），或在必须保留原编号时直接传全长 `aln` 并用 `coord_grid(xlim = c(316, 335))` 视口缩放。

## 在多人协作脚本中养成显式写明 `coord_space` 的习惯 {#space-discipline}

每个叠加图层（`geom_feature()`、`geom_cuts()`、`geom_site()`、`geom_link_line()`、`geom_link_ribbon()`）都支持显式指定 `coord_space`。哪怕恰好与默认值一致，也建议在每层里明文写清 `coord_space = "column"` 或 `coord_space = "source"`，几个月后协作者接手维护时绝无歧义。

## 在下游表格拼接中妥善处理空位返回的 `NA` {#na-gap-safety}

将比对结果回填至 UniProt 结构域或变异表时，务必先显式处理 `is.na(pos)` 的空位行，切忌直接做数值区间连接。悄悄丢弃 `NA` 行等同于把缺失突变从分析里抹除——而缺失往往是比对中最具生物学意义的变异类型之一。

## 坐标空间错位的常见排查 {#spaces-troubleshoot}

- **高亮框恰好偏离目标基序一两格：** 检查上游是否出现了空位导致列号与 `pos` 脱钩——序列编号注释请切换为 `coord_space = "source"`。
- **`map_alignment_position()` 提示缺少列：** 确认查询表包含 `seq_id` 与 `pos`（对应 `from = "source"`）。
- **青绿高亮框意外横跨两格空位：** 这是 `coord_space = "source"` 诚实且正确的表现——第 `4` 与第 `5` 碱基确实分居缺失两端！
- **裁剪窗口后刻度变成 `1..20` 而非 `316..335`：** 改为把全长比对传给 `coord_grid(xlim = c(316, 335))` 做视口放大，而非用 `substr()` 截短字符串。

## 配合 `alignment_cells()` 与 `dplyr` 快速审计覆盖率 {#cells-dplyr}

因为 `alignment_cells(aln)` 是标准的整洁数据框，核查每条序列的非空位长度或揪出过短残缺片段只需一行简洁代码（`alignment_cells(aln) |> dplyr::count(seq_id, is_gap)`）。读入 `read_aligned_fasta()` 后立即跑一次，就能把残缺序列提前拦在共性计算之外。

## 叠加酶切或配对弧线前先用单框复核坐标 {#verify-before-overlay}

制作同时包含轨带、跨空位框、酶切口与配对弧线的复杂网格图时，先单独加上一个 `geom_feature()` 核验框渲染一遍，确认左右边框严丝合缝卡在目标碱基上，再继续叠加其余复杂图层。

## `coord_space = "source"` 如何忠实表达横跨缺失的连续基序 {#split-deletions}

想象一段真实位于 `Mut` 第 `3..6` 位（`AACC`）的转录因子结合基序，仅仅因为参考序列 `Ref` 在中间多出两个祖先插入碱基（`TT`），比对就在 `A` 与 `C` 之间插进了两格短划线。在真实的 `Mut` DNA 分子里，磷酸二酯键其实从 `A4` 直接连向 `C5`，毫无断开！使用 `coord_space = "source"` 把高亮框忠实横跨过空位，恰恰提醒了读者：短划线只是跨物种对齐工具，物理分子本身连续完整。

## 用 `map_alignment_position()` 批量核验 PCR 引物落点 {#primer-map}

在一组 `10` 条已对齐病毒序列上设计简并通用引物时，把参考株的引物 `5'` 与 `3'` 端点直接传给 `map_alignment_position(aln, pts, from = "source", to = "alignment")`。返回的 `column` 列号会立刻告诉你：引物的 `3'` 端究竟稳落在保守位点上，还是恰好撞上了某个分离株的特异性缺失空位。

## 核对 `map_alignment_position()` 返回的 `is_gap` 与 `status` 标记 {#status-flags}

调用坐标映射函数后，千万别跳过 `status` 检查！正常的非空位查询返回 `status = "available"` 并附带精确的 `column`、`pos` 与 `letter`；一旦某个查询坐标越界或 `seq_id` 拼错，返回表会给出明确的状态与 `reason` 原因，彻底杜绝自动化流程里的静默漏标。

## 在结构生物学论文中明示残基编号基准 {#struct-numbering}

结构生物学论文习惯沿用某条代表性晶体结构的经典编号（例如查尔酮合酶里的 **`His303`**，在 `protein-aligned.fasta` 中实际位于 **`column = 319`**）。在图注里把两者一并交代清楚（如 `His303, alignment col 319`）并用 `coord_space = "source"` 精确锚定，后续读者就无需对着空位苦苦数格子换算。

## 认识 `alignment_cells()` 在 `DNA`、`RNA` 与 `AA` 中的统一结构 {#cells-alphabets}

无论你的比对装的是 DNA 碱基（`alphabet = "DNA"`）、RNA 碱基还是氨基酸（`alphabet = "AA"`），`alignment_cells(aln)` 始终保证完全统一的列名契约（`row_id`、`column`、`seq_id`、`pos`、`is_gap`、`letter`、`alphabet`、`alignment_id`）。基于 `alignment_cells()` 编写的质控函数，可以在启动子、核酶与酶活性中心项目之间直接复用。

## 出现重复 `seq_id` 行时用 `row_id` 精确区分锚点 {#space-dup-rowid}

当同一张网格图里偶尔出现同一条序列的两份展示实例（如分别对齐到不同结构异构体）时，单靠 `seq_id` 会产生歧义。在叠加图层上同时传入唯一的 **`row_id`**，就能让 `coord_grid()` 将高亮框与酶切标记稳稳钉在目标 `seq_id` 行上。

## 给结构生物协作者导出一份 `column ↔ pos` 对照表 {#export-map-csv}

做定点突变的实验合作者只关心自己质粒上的*源坐标*（如 `His303`），而生信同事交流时常说比对*列号*（如 `col 319`）。把 `map_alignment_position()` 的输出顺手保存为一份轻量对照表，两边沟通瞬间无缝对接，彻底终结“怎么又差了两格”的反复确认。

## 在含空位 DNA 上绘制 `geom_cuts()` 前核查 `coord_space` {#cuts-space-check}

限制性内切酶切割的是真实 DNA 分子的磷酸二酯键，而不是比对软件插进去的短划线。绘制粘性末端之前，务必先确认手中坐标究竟来自 `find_restriction_sites()` 对原始无空位序列的扫描（`coord_space = "source"`）还是已经换算过的比对列边界（`coord_space = "column"`）。

## 在图注里写明无空位参考残基范围 {#doc-ref-bounds}

只要基序框采用了 `coord_space = "source"` 并锚定某条参考行，就在图注里点明（例如“青绿框标出 `Mut` 的 `3..6` 位并跨过比对空位”），读者一眼就能理解线框为何横跨短划线。
