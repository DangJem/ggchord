掌握单对点阵图与四序列矩阵的读法后，下一步是在双轴上更有条理地组织多序列矩阵比较。`layout_dotplot()` 可以分别为 X（查询）轴与 Y（目标）轴独立控制序列排序、显示方向、序列间距以及进化支分组。

## 双轴支系分组并叠加 k-mer 词云与 HSP 线段 {#grouped-matrix}

向 `layout_dotplot()` 同时传入 `x_group_by = seq_groups(...)` 与 `y_group_by = seq_groups(...)`，可在支系之间插入更宽的视觉沟槽（`x_group_gap`、`y_group_gap`），而支系内部仍保持紧凑间距（`x_gap`、`y_gap`）。配合 **`geom_seq_group_label(axis = "x", side = "top", bracket = TRUE)`** 与 **`geom_seq_group_label(axis = "y", side = "right", bracket = TRUE)`**，可在矩阵外缘印出醒目的支系括号标题。

在同一矩阵内叠加两层互补证据，可同时看清细粒度保守重复与过滤后的宏观共线性结构：

- **`find_kmer_matches(..., k = 17, strand = "both")`** 配合 **`geom_dotplot_point()`** 将全部精确正向与反向互补 17-mer 匹配呈现为利落的背景点云。
- **`geom_dotplot_segment()`** 叠加按相似度着色的 BLASTN HSP 区间（`scale_colour_identity_pct()`），清晰区分连续同源大块与零散短重复。

{{example:dotplot-marginal-tracks}}

## 调优 k-mer 词长 `k` 与链向模式 {#kmer-tuning}

选择词长 `k` 是在灵敏度与背景噪点之间做权衡：

| 词长 `k` | 最适用场景 | 视觉效果 |
| --- | --- | --- |
| `11`–`13` | 分化度较高基因组或短质粒（<10 kb） | 灵敏度高；随机背景噪点相对更密 |
| `15`–`19` | 近缘噬菌体、细胞器基因组或质粒家族 | 对角线清晰锐利，背景噪点极少 |
| `21`–`31` | 大型染色体或高相似度共线性速检 | 精确保守核心极为干净，计算迅速 |

只要希望倒位以斜向下降对角线的形式与上升正向对角线同框呈现，请始终设置 `strand = "both"`。

> **数据与操作延伸阅读：** 来源坐标如何映射至多面板点阵见[坐标、实例与身份](coordinates-identity.md)，序列统计与基序检索工具见[内建序列检索、翻译与统计](sequence-biology.md)。
