当多序列点阵矩阵按支系在横纵双轴分组、把细粒度 k-mer 重复叠加在筛选后的 HSP 线段之下，并沿着矩阵边际对齐 GC 含量等定量信号时，整幅矩阵的可读性会显著提升。

## 双轴分组并叠加 k-mer 点与 HSP 线段 {#grouped-matrix}

在 `layout_dotplot()` 中传入 `x_group_by = seq_groups(...)` 与 `y_group_by = seq_groups(...)` 可在支系间拉开留白（`x_group_gap`、`y_group_gap`），再通过 `geom_seq_group_label(bracket = TRUE)` 在轴边加上分组括线。将 `geom_dotplot_point()`（17-mer 精确匹配）铺在 `geom_dotplot_segment()`（按一致性着色的 BLASTN HSP）下方，可同时对照零散短重复与连续共线区段。

{{example:dotplot-marginal-tracks}}

## 用 `ggchord_fusion()` 为点阵图挂载边际定量轨带 {#marginal-tracks}

在架构设计上，`coord_dotplot()` 是双轴比较画布，直接接受 `geom_dotplot_point()` 与 `geom_dotplot_segment()`（以及 `geom_link_line()` 与 `geom_link_ribbon()`）图层。当需要在点阵图上方或侧边挂载边际定量轨带（如 GC%、基因密度或覆盖度）时，使用 **`ggchord_fusion()`** 与 **`layout_fusion_grid()`** 将一条精简的 `coord_collinear()` 轨带面板与 `coord_dotplot()` 面板组合在一起即可：

{{example:dotplot-fusion-marginal}}

由于上下两个面板读取的是同一份 `pUC19` 参考序列，上方共线性轨带中的 GC 高峰会直接对齐下方自比对点阵图的对应坐标区间。

## 调节 k-mer 词长 `k` 与链方向模式 {#kmer-tuning}

| 词长 `k` | 典型适用场景 | 视觉权衡 |
| --- | --- | --- |
| `11`–`13` | 分化较远位点或小型质粒（< 10 kb） | 灵敏度高；背景随机点较密 |
| `15`–`19` | 近缘噬菌体、质粒、细胞器基因组 | 主斜线清晰，背景干净 |
| `21`–`31` | 大型基因组或严格核心共线性 | 噪声极少；检索最快 |

只要希望倒位重复与正向重复一同以向下/向上斜线呈现，就在 `find_kmer_matches()` 中设置 `strand = "both"`。

> **数据与操作延伸阅读：** [坐标、实例与标识](coordinates-identity.md)以及[序列检索、翻译与统计](sequence-biology.md)。

继续阅读完整四基因组全对全矩阵实战案例：[四序列比对矩阵旗舰案例](case-dotplot.md)。
