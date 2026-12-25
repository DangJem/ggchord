当分析深入到单个核苷酸或氨基酸残基时，切换到 `coord_grid()`。每一行代表一条序列，每一列对应一个离散位置，让缺口、替换、一致序列条带与序列标识保持严格纵列对齐。

## 向 `coord_grid()` 传入数据的三种方式 {#ordinary}

`ggchord` 在概念上严格区分未比对序列与多序列比对，同时让绘图调用极其简洁：

1. **普通未比对序列网格（`as_ggchord_grid()`）**：各序列均从局部第 1 位起步，不虚构缺口也不暗示列同源。将返回的规范表直接传给 `ggchord(cells)` 即可。
2. **多序列比对（`as_ggchord_alignment()` 或 `read_aligned_fasta()`）**：每个单元格记录比对列号 `column`，以及真实的 1 基源残基位置 `pos`（缺口 `-` 记为 `NA`）。把比对对象直接传入 **`ggchord(aln)`** 即可，无需编写 `aes()`。
3. **普通无类型数据框**：若从自定义 `data.frame` 起步，映射 `aes(seq_id = ..., pos = ..., letter = ...)`（或使用三参数位置简写 `ggchord(df, aes(seq_id, pos, letter))`），按需在 `geom_grid()` 中传入 `alphabet` 普通参数——缺口与任意单字符均可直接绘制。

先看一个用 `as_ggchord_grid()` 绘制的未比对启动子基序网格——三条不等长序列分别止于 12、10 和 14 位，绝不凭空补齐短横线：

{{example:grid-unaligned}}

## 比对矩阵、一致序列、序列标识与自动换行 {#alignment}

接下来将四序列 DNA 比对对象（`as_ggchord_alignment()`）直接传入 `ggchord(aln)`，并组合 `geom_grid()`、`geom_consensus()` 与 `geom_logo()`。`layout_grid(columns_per_line = 7)` 可将较长的比对优雅折行，同时完整保留精确列号刻度。

{{example:grid-basic-alignment}}

在每个折行区块中由下至上依次阅读：

1. **`geom_grid()`** 绘制着色残基单元格与显式缺口单元格（`-`）。
2. **`geom_consensus()`** 展示每列占多数的非缺口字母（平票记为 `+`，全缺口列记为 `-`）。
3. **`geom_logo(method = "bits")`** 按香农信息量缩放字母高度（也支持 `method = "probability"` 与 `"count"`）。
4. **`geom_grid(reference = ...)`** 切换至参考点差模式，将与参考行相同的残基弱化为点号，让变异一目了然。

> **数据与操作延伸阅读：** [字符位置与换行查询](residue-positions.md)以及[标准数据表](standard-tables.md)。

下一节：在[网格上的轨带、切点与弧线](grid-annotations.md)中叠加定量轨带、源坐标基序框、交错酶切边界与配对弧线。

## 旗舰图 {#flagships}

查看 60 列真实植物**查尔酮合酶（CHS）**蛋白质比对旗舰图：整合催化位点注释、香农比特序列标识、保守性柱轨带与柔和生化残基配色。

{{flagships:grid-guide}}
