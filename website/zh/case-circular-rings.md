三种经典实验室载体——最简大肠杆菌克隆骨架 **`pUC19`**（`2.7 kb`，内环）、噬菌粒载体 **`pBluescript II SK(+)`**（`3.0 kb`，中环）以及哺乳动物表达载体 **`pcDNA3.1(+)`**（`5.4 kb`，外环）——是如何在演化谱系中继承与倒位核心功能模块的？本旗舰案例使用 `coord_circular(rings = "groups")` 对 `flagship_circular_example` 中的六组保守模块做同心三环可视化。

{{figure:case-circular-rings}}

**快速读图路线：** 先从 12 点钟对齐缺口由外向内读出三环名称与总长，再沿着相邻环间走廊逐条追踪流带：**`lacZα`**、**`ori`** 与 **`AmpR`** 正向串联贯穿 `pUC19` → `pBluescript II SK(+)` → `pcDNA3.1(+)`，而 **`f1 ori`** 在 `pBluescript II SK(+)` 与 `pcDNA3.1(+)` 之间发生了清晰的 `429 bp` 倒位扭转。外环 `pcDNA3.1(+)` 周界环绕 `300 bp` 滑动窗口 GC% 曲线与水平折线标注，两条内走廊始终清爽宁静。

## 1. 直接用 `find_kmer_matches()` 提取保守功能模块 {#inputs}

脚本无需依赖外部比对文件，直接调用 `find_kmer_matches()`（`strand = "both"`）在相邻质粒对之间扫描精确 `19-mer` 匹配，提取每个模块的主对角线簇并自动区分正向共线性与倒位模块（`f1 ori`）。

{{step:case-circular-rings:source}}

## 2. 分配同心环、对齐顶部缺口与双面功能模块 {#rings}

`layout_sequences(group_by = seq_groups(...))` 严格按由外向内顺序分配三环，各 `layout_ring()` 以 `start_angle = -angular_gap / 2` 在 12 点钟精准对齐缺口容纳环名。低饱和连带借助 `position_offset_ends()` 略微回缩留白，而 **`pBluescript II SK(+)`** 把 **`lacZα`** 置于*内侧面*（朝向 `pUC19`）、把 **`f1 ori`** 置于*外侧面*（朝向 `pcDNA3.1(+)`），彻底避免两走廊互相挤压！

{{snippet:case-circular-rings:rings}}

## 3. 将 GC% 轨带与外圈标注严格限定在外环 {#tracks-labels}

`layout_track(..., rings = "Outer")` 把 `300 bp` 滑动窗口 GC% 轨带严格限定在 `pcDNA3.1(+)` 外周，水平折线标注也只排布在宽阔的外圈周界——两条环间走廊因此保持极致清爽。（说明：本发表图在顶部缺口内用 `geom_text()` 精细叠排环名；日常单环或多环图直接使用 `geom_seq_label()` 与 `geom_seq_label_circle_center()` 即可自动标注。）

{{snippet:case-circular-rings:tracks-labels}}

## 4. 设计取舍与按自身数据改写指南 {#adapt}

| 设计要素 | `case-circular-rings.R` 实现方式 | 为何有效及如何改写 |
| --- | --- | --- |
| 对齐 12 点缺口 | `layout_ring(..., angular_gap = ..., start_angle = -angular_gap / 2)` | 整齐叠放三环标题而不压住闭环轨道 |
| 中环双面模块 | `lacZα` 放内侧；`f1 ori` 放外侧 | 将最繁忙中间环的拥挤度直接减半 |
| 定向 GC% 轨带 | `layout_track(..., rings = "Outer")` | 避免空白轨带小轴污染内部环间走廊 |
| 连带呼吸留白 | `position_offset_ends()` 负 `mm` 偏移 | 防止连带端面涂抹覆盖模块箭尖 |

## 完整可运行脚本 {#complete}

在干净的 R 会话中使用 `ggchord` v0.50.0-beta.2 运行完整脚本，即可复现本页顶部展示的完整同心三环成图。

{{example:case-circular-rings}}
