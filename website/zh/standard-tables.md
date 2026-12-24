参考表只需说明来源和全长。图层说明在这些来源上观察到了什么。画两条关系不需要复制参考。分别准备数据，先检查表头，再添加几何图层。

## 从字符串到数据列 {#prepare}

```{.r}
library(ggplot2)
library(ggchord)
raw <- c(A = "AACCGGTT", B = "AACCTGTT")
ref <- as_ggchord_seq(raw, alphabet = "DNA")
feature <- data.frame(seq_id = "A", start = 2, end = 4, type = "CDS")
link <- data.frame(
  seq_id = "A", start = 2, end = 4,
  seq_id2 = "B", start2 = 3, end2 = 5,
  strand = "+", strand2 = "-"
)
ref[c("seq_id", "length")]
head(feature)
head(link)
p <- ggchord(ref) +
  geom_seq(aes(seq_id = seq_id, length = length)) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, fill = type),
    data = feature
  ) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2
    ),
    data = link
  )
p + coord_collinear()
p + coord_chord()
p + coord_spokes()
p + coord_sankey()
cells <- as_ggchord_grid(raw, alphabet = "DNA")
ggchord(
  data = cells,
  mapping = aes(
    seq_id = seq_id, row_id = row_id, column = column,
    pos = pos, letter = letter, alphabet = alphabet
  )
) +
  geom_seq(aes(seq_id = seq_id, length = length), data = ref, shape = "none", inherit.aes = FALSE) +
  geom_grid() +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end),
    data = feature, inherit.aes = FALSE
  ) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2
    ),
    data = link, inherit.aes = FALSE
  ) +
  coord_grid()
```

构建时，坐标系决定如何使用 `ggchord(data = ...)` 提供的默认表。连续视图使用参考表，`coord_grid()` 使用单元表。网格示例另用独立的 `geom_seq()` 图层提供完整参考，以核验来源位置。

两条参考全长均为 8。第 2–4 位占三个单元，边界在 1 和 4。`strand2` 表示第二端的链向，不表示箭头或显示翻转。不同图层可以用 `aes(fill = type)` 或 `aes(y = depth)` 映射元数据。外部表用 `as_ggchord_feature()` 和 `columns` 转换；GRanges 对象交给同一辅助函数，无须列映射。不要用美学映射重命名结构列。

## 字段字典 {#fields}

科学标识是字符串，参考标识和全长均不可缺失。坐标为精确整数，切口以外从一开始。参考默认单位为 `bp`，氨基酸须声明 `aa`。已知拓扑可以是 `linear` 或 `circular`，与视图无关。原始序列列对绘图只是元数据。HSP 的比对列数用 `alignment_length`，百分一致性用 0–100 范围的 `identity_pct`。单碱基端点或缺失链向都不能证明正向遍历。

| 角色 | 必需字段 | 可选字段示例 | 约束 |
| --- | --- | --- | --- |
| `reference` | `seq_id length` | `seq_unit topology alphabet sequence` | 唯一非空字符串和正的精确整数。全长不是显示宽度。 |
| `feature` | `seq_id start end` | `strand feature_id type label segments` | 有序闭区间；分段特征用分段表。 |
| `site` | `seq_id pos` | `feature_id strand label` | 一个来源残基位置。 |
| `cut` | `seq_id pos` | `cut_top cut_bottom cut_status` | 锚点是残基。切口是 0…L 之间的边界，也可未知。 |
| `point_link` | `seq_id pos seq_id2 pos2` | `link_id row_id row_id2 instance_id instance_id2` | 两个位置须分别落在各自来源上。 |
| `interval_link` | `seq_id start end seq_id2 start2 end2` | `strand strand2 direction identity_pct alignment_length` | 两端各自有序。一致性为百分数，不是比例小数。 |
| `point_signal` | `seq_id pos` | `value value_unit` | 映射数值观测或显式指定统计。 |
| `interval_signal` | `seq_id start end` | `value value_unit` | 窗口观测，不等同于窗口内残基数。 |
| `residue` | `seq_id pos letter alphabet` | `instance_id` | 每个来源位置一个非空位字符。 |
| `grid` | `seq_id row_id column pos letter alphabet` | `is_gap seq_unit strand source_scope` | 局部列不表示同源关系。 |
| `alignment` | `alignment_id seq_id row_id column pos letter alphabet` | `is_gap strand seq_unit source_scope` | 行列交点各一个单元，空位无来源位置。 |
| `window` | `instance_id seq_id start end` | `orientation` | 每个窗口须有独立显示实例。 |

## 区分三类身份 {#identity}

A–B–A 视图只有两条参考，使用三个 `instance_id`。同一来源可对应多条比对行，必要时通过 `row_id` 和 `row_id2` 选择。第一端没有后缀，第二端添加 `2`。在全长 1,000 的环状序列上，跨原点特征可分成 900–1,000 和 1–100 两段，不能写成反序区间。另见[重复实例](multi-sequence-layout.md)、[网格](grid-guide.md)和[轨道标度](scale-scope.md)。

点连接和区间连接均可用 `row_id` 和 `row_id2` 选择 Grid 行，用 `instance_id` 和 `instance_id2` 区分重复展示，或用 `panel_path` 和 `panel_path2` 指定 Fusion 面板。同一 Fusion 面板内，`facet` 和 `facet2` 接收由分面值组成的命名列表。这些选择字段定位显示目标，不会新增来源。

信号表的 `value_unit` 为非空的观测单位字符串或 `NA`，与轨道高度无关。Grid 中的 `display_col` 和 `display_row` 是几何保留字段。只有比对允许出现空位：每个 `-` 或 `.` 都保留所在列，且 `pos = NA`。

用 `data_report()` 追溯输入记录。使用布局导出的图层几何前，先检查 `stage_status`。位置查询返回的 `x` 和 `y` 是显示坐标，不能替代 `seq_id` 和 `pos`。若无法定位，可查阅 `status` 和 `reason`。

## 转换、清洗、校验并报告外部表格 {#coercion-workflow}

当外部表格带有自定义表头（如 `contig`、`from`、`to`、`pid`）时，可使用 `as_ggchord_*()` 系列函数（`as_ggchord_seq()`、`as_ggchord_feature()`、`as_ggchord_link()`、`as_ggchord_grid()`）配合显式 `columns = c(...)` 映射完成规范化，而不会静默猜测列名。将相关表格封装为一个 **`ggchord_data()`** 对象，用 **`clean_ggchord_data()`** 清理标签或坐标，用 **`validate_ggchord_hierarchy()`** 校验多级基因组归属，并用 **`data_report()`** 审阅汇总报告。

{{example:data-coercion-validation}}
