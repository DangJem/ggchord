把四条基因组换成从共同轮毂向外辐射的笔直标尺——既保持刻度毫无弯曲畸变，又让全部 20 个编码基因清晰可辨——整张比较图会呈现怎样的读感？本旗舰案例复用与[四基因组弦图旗舰](case-chord.md)完全相同的 **12 条 BLAST HSP 与 20 条 CDS 注释**，仅将投影从 `coord_chord()` 切换为 `coord_spokes()`。

{{figure:case-radial}}

**快速读图路线：** 先扫视四角外端的登录号（`MT108731.1`、`MT118296.1`、`OQ646790.1`、`OR222515.1`）——`start_angle = -45` 把它们稳稳收进了 `45°` 对角角落。顺着彩色骨架箭头辨认展示方向（`orientation = comparison$orientation`）。注意**实线边框**（`neighbour`）连接圆周相邻辐条，而**虚线边框**（`across`）跨越非相邻序列对；连带内部填充色则完全独立地编码核苷酸一致性（`Identity (%)`）。

## 读取共享数据并构建稳定 CDS 键 {#inputs}

脚本载入 `flagship_comparison_example$radial`，为每条编码序列生成确定的 `feature_id` 键（`seq_id/start/end/strand`），并将较长的基因功能注释按固定宽度折行（`OQ646790.1` 按 `15` 字符，其余按 `19` 字符），使标签框紧凑地安放在对角扇区留白里。

{{snippet:case-radial:inputs}}

## 独立于一致性对辐条连接路线分类 {#layers}

绘图之前，脚本先计算四辐圆周上的索引间距：距离为 `1` **或** `3`（`length(spokes) - 1L`）均属于**相邻辐条**（第 4 条在圆周上紧邻第 1 条）；距离为 `2` 则属于**跨辐条**（`across`）正对连接。

{{snippet:case-radial:routes}}

查看 12 条 HSP 分别落在两类路线中的数量统计：

{{step:case-radial:routes-count}}

## 解耦连带美学、骨架与独立作用域 CDS 配色 {#drawing}

绘图链路中**三条视觉规则彼此完全解耦**：连带填充映射 `identity_pct`（`scale_fill_identity_pct()`），连带边框线型 `linetype` 映射 `route_class`（`solid` 对 `dashed`，隐藏图例以免分散配色注意力），而 `geom_gene(id = "genes")` 则借助 `scale_for(..., layers = "genes")` 独占离散 `Strand` 填充调色板。开启 `avoid = "smooth"` 后，凡是连带逼近辐条处都会自动沿基因箭头雕出平滑避让领口。

{{snippet:case-radial:drawing}}

## 设计取舍与按自身数据改写指南 {#adapt}

| 设计要素 | `case-radial.R` 实现方式 | 为何有效及如何改写 |
| --- | --- | --- |
| 对角四角构图 | `coord_spokes(start_angle = -45, inner_radius = 0.27, fit = "labels", clip = "off")` | 把四条长序列名收进方形画布四角，避开 3/9 点钟边缘 |
| 相邻 vs. 跨辐条 | `route_class` 映射至 `linetype`（`solid` / `dashed`） | 一眼区分邻近扇区连接与横跨轮毂连接 |
| 作用域基因标签 | 针对 `12 × 10.5 in` 画布精调的逐 CDS `label_layout_fixed()` 偏移 | 日常探索草图可直接替换为单次 `geom_gene_label(..., label_layout = label_layout_repel())` |
| 底部共享色条 | `guide_coloursteps(direction = "horizontal", even.steps = FALSE, show.limits = TRUE)` | 在底边呈现清晰的 `50/80/90/95/100` 非均匀一致性分档 |

## 完整可运行脚本 {#map}

在干净的 R 会话中使用 `ggchord` v0.50.0-beta.3 即可复现本页顶部 `12 × 10.5 in`、`144 dpi` 的完整成图。

{{example:case-radial}}
