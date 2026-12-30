{{figure:case-fusion-tracks}}

这一双面板 Fusion 组合图将**五轨弦图总览**（**A**）与**无框多轨密码子比对**（**B**）并排串联，横跨四株完整噬菌体基因组（`MT108731.1`、`MT118296.1`、`OQ646790.1` 与 `OR222515.1`）。与只放大单条序列不同，四条彩色虚线同时从四株基因组的直系同源**核糖核苷酸还原酶大亚基（`RNR-L`）**位点引出，以零交叉的方式汇聚为同一组 54 bp（18 个 `+0` 阅读框密码子）序列比对。

## 构建五组正交全基因组轨带与四株 RNR-L 共线性位点 {#inputs}

全部输入直接取自 `genome_comparison_example` 与 `flagship_fusion_example`。在图 **A** 中，弦图骨架展示主要 CDS（`>= 850 bp` 或具名产物），以 `geom_feature()` 高亮四株直系同源 `RNR-L` 编码区，以 `geom_site()` 标记精确的 54 bp 汇聚中点，并用柔和的 `geom_link_line()` 连接这四个锚点。

{{snippet:case-fusion-tracks:inputs}}

图 **A** 的五圈外轨各自表达完全不同的真实生物学指标，均直接由随包 FASTA 序列与 BLASTn 比对计算而来，没有任何重复信号：

1. **Ring 1（`geom_track_tile()`）** — 滑动窗口 GC 含量（`54–68%`，暖沙至陶土色）。
2. **Ring 2（`stat_coverage()`）** — 多基因组 BLASTn HSP 同源深度（`0–3.2×`，柔梅紫）。
3. **Ring 3（`geom_track_area()` + `geom_track_line()`）** — GC 偏斜 `(G-C)/(G+C)`（`-0.11` 至 `+0.11`，钢岩蓝）。
4. **Ring 4（`geom_track_step()` + `geom_track_point()`）** — 跨株共有 11-mer 匹配率（`0–100%`，松苔绿并标出前 10% 峰值点）。
5. **Ring 5（`geom_track_bar(baseline = 0)`）** — 嘌呤偏斜 `(R-Y)/(R+Y)`（`-0.09` 至 `+0.09`，暖赭与冷岩灰）。

{{step:case-fusion-tracks:signals}}

## 在弦图外周排布五圈互不冗余的轨带 {#chord}

三项布局细节让五圈弦图保持清爽易读：第一，`position_offset_ends(offset = -4.5, offset2 = -4.5)` 将内部 Ribbon 与点连接向圆心回缩，避免压住箭头与特征块；第二，精选主要 CDS 统一置于骨架外侧（`position_offset(1.9)`），并在 Ring 1 前留出 `4.6 mm` 呼吸带；第三，`layout_sequences(gap = c(8, 8, 8, 38))` 搭配 `coord_chord(start_angle = 19)` 在 12 点钟开辟走廊，让五枚同色轨道标题水平对齐排布在五圈弧尖之间。

由于骨架、CDS 箭头、`RNR-L` 编码块、锚点菱形与锚点连线共享同一个离散标度 `scale_colour_manual(aesthetics = c("colour", "fill"))`，`ggchord` 会自动为四株基因组生成紧凑的**五角色组合图例**。

{{snippet:case-fusion-tracks:chord}}

## 将四个位点汇聚为无框 18 × 3 密码子比对 {#grid}

图 **B** 将 54 bp 比对折排为三段 6 密码子区块（`columns_per_line = 18L`），使长宽比自然匹配左侧弦图。设置 `panel.border = element_blank()` 与 `axis.line = element_blank()` 可彻底移除发表主题自带的 L 形轴线外框；将行序由上至下设定为 `MT108731.1`、`OR222515.1`、`MT118296.1`、`OQ646790.1`，刚好对应它们在图 **A** 上的锚点高度。

每个区块上方将 `geom_logo()` 与共享的香农保守度轨带（`geom_track_col()` + `geom_track_step()`）叠加；下方用 `geom_track_tile()` 将 `+0` 阅读框中的每一列划分为**不变位点（Invariant）**、**同义替换（Synonymous SNP）**或**非同义替换（Nonsynonymous SNP）**。

{{snippet:case-fusion-tracks:grid}}

## 以零交叉轨迹连接弦图锚点与比对行 {#assembly}

`ggchord_fusion(..., guides = "collect")` 将图例统一收拢到跨全幅的均衡两行底栏中，使五档比例 `Identity (%)` 色条（`96 mm`）与 `Ring 1: GC (%)` 渐变色条（`58 mm`）都能舒展阅读。四条 `geom_link_line()` 虚线将每株基因组在图 **A** 上的 `RNR-L` 中点精准连入图 **B** 对应行的第 1 列。

{{snippet:case-fusion-tracks:assembly}}

## 值得复用的设计要点 {#design-notes}

| 设计要素 | `case-fusion-tracks.R` 实现方式 | 为何有效及如何改写 |
| --- | --- | --- |
| 五圈正交轨带 | GC%、BLASTn 深度、GC 偏斜、11-mer 共有率、嘌呤偏斜 | 完整演示 `tile`、`stat_coverage`、`area + line`、`step + point` 与基线 `bar`，零信号重复 |
| 12 点钟标题走廊 | `gap = c(8, 8, 8, 38)` 与 `start_angle = 19` | 在五圈弧尖之间留出无遮挡的水平标题槽位，视觉一一对应 |
| 非冲突分色方案 | 每圈独立低饱和色系（陶土 / 梅紫 / 钢蓝 / 松苔 / 赭石） | 避免轨带配色与四株骨架色或密码子替换色块撞车 |
| 零交叉平行汇聚 | 让 `layout_grid(order = ...)` 匹配图 A 锚点高度 | 将四条跨面板虚线整理为清晰平行的视觉桥梁 |
| 五角色组合图例 | 共享 `aesthetics = c("colour", "fill")` 离散标度 | 单个图例项同时概括骨架、CDS、特征块、锚点菱形与连线 |

## 完整可复现脚本 {#map}

在全新的 R 会话中运行下方完整脚本，即可在 `14.4 × 9.2 in` 画布、`120 dpi` 下复现整幅成图。

{{example:case-fusion-tracks}}
