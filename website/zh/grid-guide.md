当科学问题细化到逐个字符——逐行对照核苷酸或氨基酸残基时，切换到 `coord_grid()`。每一行展示一条序列，每一列承载一个离散字符位置，使空位、替换、一致序列投票与序列标识始终保持严格对齐。

## 普通字符网格与多序列比对的区别 {#ordinary}

`ggchord` 严格区分两种本质不同的字符表：

- **普通序列网格**（`as_ggchord_grid()`）：长度不等的序列各自从局部第 1 列起步，绝不虚构同源关系或填充缺失格。
- **多序列比对**（`as_ggchord_alignment()` 或 `read_aligned_fasta()`）：每个单元格同时记录显式 `alignment_id`、比对列号 `column`，以及真实的一基来源位置 `pos`——若该格为空位（`-`），则为 `NA`。

空位只占一个比对列，绝不占用来源序列位置。通过 `layout_grid()` 筛选可见行只会改变展示内容，不会静默篡改底层比对的分母。

## 比对矩阵、一致序列、序列标识与折行 {#alignment}

使用 `alignment_cells()` 将比对对象展开为标准单元表，在 `ggchord()` 中显式映射必需角色，再依次叠加 `geom_grid()`、`geom_consensus()` 和 `geom_logo()`。配合 `layout_grid(columns_per_line = ...)` 可将较宽的比对干净折成多块显示，同时在每一块的坐标轴上保留原始比对列号。

{{example:grid-basic-alignment}}

自下而上阅读各个视觉层：

1. `geom_grid()` 绘制着色的核苷酸单元与观测字符；空位保持白色 `-` 格（`pos = NA`）。
2. `geom_consensus()` 汇总每一列中占多数的非空位残基（平票记为 `+`，全空位列记为 `-`）。
3. `geom_logo(method = "bits")` 按信息量堆叠字母高度（也支持 `method = "probability"` 或 `"count"`）。
4. `geom_grid(reference = "Seq1")` 可选地将与参考行相同的残基显示为中点（`·`），同时保留原始字母用于着色与位置查询。

> **数据与操作延伸阅读：** `read_aligned_fasta()`、`alignment_statistics()` 与跨折行查询 `map_alignment_position()` 见[字符位置与折行查询](residue-positions.md)，完整单元表结构见[标准科学数据表](standard-tables.md)。

继续阅读[网格上的轨带、切点与配对弧线](grid-annotations.md)。

## 旗舰图 {#flagships}

查看基于七条真实叶绿体 DNA 序列的完整比对网格旗舰图，整合插入缺失、一致序列、序列标识、占空率柱轨与边界切点。

{{flagships:grid-guide}}
