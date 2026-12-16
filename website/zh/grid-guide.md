## 长度相同不等于已经比对 {#ordinary}

网格只负责排列字符。普通序列的局部列号从一开始，每条序列保留自身长度。请显式选择 `DNA`、`RNA` 或 `AA`。不会为短序列虚构观测。使用 `coord_grid()` 时，传给 `ggchord(data = ...)` 的单元表定义行列。图层可以按任意顺序绘制这些单元的子集。

```{.r}
library(ggchord)
plain <- as_ggchord_grid(c(A = "ACG", B = "ACTG"), alphabet = "DNA")
head(plain)
ggchord(data = plain) +
  geom_grid() +
  coord_grid()
```

## 空位占比对列，不占来源位置 {#alignment}

以下教学字符串已经比对。`alignment_id` 是表中的显式字段。A 行第 3 列为空位，`pos = NA`；第 4 列才是第 3 个碱基。绘图使用展开后的单元表。要改变统计分母，请在计算前选择比对数据；用 `layout_grid()` 选择可见行不会改变分母。

```{.r}
a <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), "DNA", alignment_id = "lesson")
cells <- alignment_cells(a)
head(cells)
alignment_statistics(cells)[c("column", "n_total", "n_gap", "consensus")]
ggchord(data = cells) +
  geom_grid() +
  geom_consensus() +
  geom_logo() +
  coord_grid()
```

第 3 列有两个观测和一个空位；非空位票选结果为 T。平局标 `+`，全空位列标 `-`。Logo 频率只用标准字母作分母。连接不能跨换行块。随包 FASTA 和换行后的来源回查见[残基位置](residue-positions.md#gap)。
