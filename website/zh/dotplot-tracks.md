在多序列点阵矩阵中，一旦按分支给双轴分组，并把细粒度 k-mer 重复云垫在筛选后的 HSP 线段之下，整张矩阵的结构立刻清晰许多。`layout_dotplot()` 分别独立控制横轴（查询）与纵轴（目标）的顺序、方向、间距和分组。

## 双轴分组并叠加 k-mer 与 HSP {#grouped-matrix}

向 `layout_dotplot()` 传入 `x_group_by = seq_groups(...)` 和 `y_group_by = seq_groups(...)` 即可在分支之间插入更宽的间隔（`x_group_gap`、`y_group_gap`），再由 `geom_seq_group_label(bracket = TRUE)` 在矩阵外缘加括号标出分组。将 17-mer 精确词点云（`geom_dotplot_point()`）铺在按相似度着色的 BLASTN HSP（`geom_dotplot_segment()`）底层，能一眼区分零散短重复与连续同源区块。

{{example:dotplot-marginal-tracks}}

## 调优 k-mer 词长 `k` 与链向模式 {#kmer-tuning}

| 词长 `k` | 典型场景 | 视觉权衡 |
| --- | --- | --- |
| `11`–`13` | 分化较大的区段或小型质粒（< 10 kb） | 灵敏度高，但随机背景噪点较多 |
| `15`–`19` | 近缘噬菌体、质粒或细胞器基因组 | 主对角线利落、背景干净 |
| `21`–`31` | 大型基因组或严格保守核心筛查 | 噪点极少、计算速度最快 |

若希望倒位重复同时呈现为右下斜线，在 `find_kmer_matches()` 中务必设定 `strand = "both"`。

> **数据与操作延伸阅读**：[坐标、单位与身份](coordinates-identity.md)、[序列检索、翻译与统计](sequence-biology.md)。
