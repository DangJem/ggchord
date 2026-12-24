本多环圆形旗舰案例取自随包真实质粒集 `flagship_circular_example`，用三层同心圆环直白呈现一条经典的分子克隆载体演进谱系：内环为精简细菌克隆奠基载体 `pUC19`（2.7 kb），中环为引入噬菌体复制原点的 `pBluescript II SK(+)`（3.0 kb），外环为进一步集成真核启动子与抗性筛选模块的哺乳动物表达载体 `pcDNA3.1(+)`（5.4 kb）。

## 在同心环廊中对齐三条质粒 {#inputs}

每层同心环只放置一条完整的环状质粒，从根源上避免多对多交叉缠绕。`layout_sequences(group_by = seq_groups(...))` 按由外向内的顺序分配三层圆环，每条 `layout_ring()` 都在 12 点钟方向留出对称的标题缺口（`start_angle = -angular_gap / 2`），使三条环的名称与长度自上而下整齐居中排列，完全不侵入骨架或连带。

借助 `find_kmer_matches()` 检索相邻环之间的精确 19-mer 连续匹配，识别出六条保守功能盒连带：`lacZα`、`ori` 与 `AmpR` 从 `pUC19` 经 `pBluescript II SK(+)` 正向传承至 `pcDNA3.1(+)`，而 `f1 ori` 在 `pBluescript II SK(+)` 与 `pcDNA3.1(+)` 之间发生了一处 429 bp 的真实反向倒位。

{{step:case-circular-rings:source}}

## 完整代码与成图 {#complete}

为保持环廊通透、零遮挡，构图采用了三项克制而精准的视觉分工：

- 去掉连带深色描边，以低饱和柔色光束退居背景，并用 `position_offset_ends()` 在连带两端与骨架箭头之间留出干净的白色呼吸缝；
- `pBluescript II SK(+)` 将 `lacZα` 排在内侧（正对内环 `pUC19`）、将 `f1 ori` 排在外侧（正对外环 `pcDNA3.1(+)`），右侧环廊因此彻底零碰撞；
- 300 bp 滑窗 GC% 轨带（`layout_track(..., rings = "Outer")`）与水平肘形引线标签全部收束在外环外围，内部环廊保持大面积留白。

{{example:case-circular-rings}}

> **延伸阅读**：多环分配（`layout_ring()`）与跨环诊断见[多环环形比较](circular-rings.md)，分图层图例与轨带纵轴作用域见[标度作用域](scale-scope.md)。
