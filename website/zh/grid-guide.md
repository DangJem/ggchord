当分析尺度深入到单个核苷酸或氨基酸时，切换到 `coord_grid()`。每一行代表一条序列、每一列对应一个离散比对位置，让缺口、碱基替换、一致序列与序列标识严格垂直对齐。

## 普通序列网格与多序列比对 {#ordinary}

`ggchord` 严格区分两类字符表格：

- **普通序列网格**（`as_ggchord_grid()`）：未比对序列各自从局部第 1 位起步，不虚构缺口，也不暗含列间同源性。
- **多序列比对**（`as_ggchord_alignment()` 或 `read_aligned_fasta()`）：每个单元格都记录 `alignment_id`、比对列号 `column`，以及真实的 1 基来源位置 `pos`——当该格为缺口（`-`）时，该位置明确为 `NA`。

缺口只占据比对列，绝不拥有来源坐标。用 `layout_grid()` 筛选展示行只改变显示集合，不会悄悄篡改底层比对坐标。

## 比对矩阵、一致序列、序列标识与折行 {#alignment}

用 `alignment_cells()` 展开比对对象、在 `ggchord()` 中显式映射各结构列，然后叠加 `geom_grid()`、`geom_consensus()` 与 `geom_logo()`。`layout_grid(columns_per_line = ...)` 可将长比对优雅折行为多块，同时在每块坐标轴上保留原始列号。

{{example:grid-basic-alignment}}

自下而上依次解读：

1. **`geom_grid()`** 绘制着色字符格与清晰的白色缺口格（`-`）。
2. **`geom_consensus()`** 汇总每列占比最高的非缺口字符（平票显示 `+`，全缺口列显示 `-`）。
3. **`geom_logo(method = "bits")`** 按香农信息量缩放字母高度（另支持 `method = "probability"` 与 `"count"`）。
4. **`geom_grid(reference = ...)`** 可开启参考点差模式，将与参考行相同的残基弱化为圆点，让突变位点立刻跳出画面。

> **数据与操作延伸阅读**：[字符位置与折行反查](residue-positions.md)、[标准科学数据表](standard-tables.md)。

继续阅读：[网格上的轨带、切点与弧线](grid-annotations.md)。

## 旗舰图 {#flagships}

查看 60 列真实植物**查尔酮合酶（CHS）**蛋白比对旗舰图，结合催化位点注释、香农比特标识、保守度轨带与低饱和生化配色。

{{flagships:grid-guide}}
