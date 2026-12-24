来自 `flagship_circular_example` 的三条真实实验质粒沿三层同心圆环呈现了一条清晰的工程演化谱系：极简大肠杆菌克隆骨架 `pUC19`（内环，2.7 kb）、噬菌粒载体 `pBluescript II SK(+)`（中环，3.0 kb），以及哺乳动物表达载体 `pcDNA3.1(+)`（外环，5.4 kb）。

## 在同心环走廊中对齐三条质粒 {#inputs}

每层圆环放置一条完整环状分子，使环间通道始终通透易读。借助 `find_kmer_matches()` 检出的精确 19-mer 片段，识别出相邻环间六组保守功能盒：`lacZα`、`ori` 与 `AmpR` 从 `pUC19` 经 `pBluescript II SK(+)` 正向延续至 `pcDNA3.1(+)`，而 `f1 ori` 在 `pBluescript II SK(+)` 与 `pcDNA3.1(+)` 之间发生了清晰的 429 bp 倒位。

{{step:case-circular-rings:source}}

## 同心环几何、连带通道与双面元件排布 {#rings}

`layout_sequences(group_by = seq_groups(...))` 按由外到内分配三层圆环，各层 `layout_ring()` 在 12 点钟方向对称留出标题开口（`start_angle = -angular_gap / 2`），让三行环名整齐叠放而不碰触骨架或连带。无描边低饱和连带配合 `position_offset_ends()` 在箭头边缘留出呼吸间隙，同时 `pBluescript II SK(+)` 将 `lacZα` 排在内侧（面向 `pUC19`）、`f1 ori` 排在外侧（面向 `pcDNA3.1(+)`），彻底避免右侧通道拥挤。

{{snippet:case-circular-rings:rings}}

## 外环 GC% 轨带与外围引线标签 {#tracks-labels}

300 bp 滑动窗口 GC% 轨带（`layout_track(..., rings = "Outer")`）与水平折线避让标签全部收拢在最外环外围，保持内部通道清爽。需要注意：本出版旗舰图使用 `geom_text()` 将三层环名精准放入 12 点钟开口；日常圆图绘图时，直接使用 `geom_seq_label()` 与 `geom_seq_label_circle_center()` 即可自动完成命名，无需手工设置坐标。

{{snippet:case-circular-rings:tracks-labels}}

## 完整代码与成图 {#complete}

{{example:case-circular-rings}}

> **相关专题：** [多环环形比较](circular-rings.md)详解 `layout_ring()` 与跨环诊断，[局部标度作用域](scale-scope.md)讲解独立图例与轨带数值轴。
