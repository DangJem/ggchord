特征排布与标签绑定在弦图、共线性图、辐条图、桑基图与圆图中遵循同一套机制。遇到密集注释时，请始终把两个决定分开处理：一是用毫米间距排开特征**实体**避免重叠，二是决定只为哪些实体绑定**文字标签**。

## 分开重叠的特征实体 {#placement}

在两个基因重叠的区段（下例中的 32–40 bp），`position_*()` 助手在毫米空间将它们分入不同车道，而绝不改动任何来源坐标：

| 位置调整助手 | 作用 |
| --- | --- |
| `position_offset()` / `position_follow()` | 按带符号毫米固定偏移，或紧跟另一命名图层的解算位置 |
| `position_lanes()` / `position_lanes_group()` / `position_lanes_manual()` | 自动分道避让、按分组分区块分道，或严格遵从指定车道号 |
| `position_lanes_strand()` / `position_lanes_transcript()` / `position_lanes_frame()` | 按生物学链向、转录本编号或六阅读框分道 |
| `position_spread()` / `position_offset_ends()` | 沿骨架散开拥挤点位，或让连带两端退离骨架 |

{{example:first-circular}}

## 对照阅读框、转录本、分组、手动与跟随车道 {#lane-gallery}

四条 1,200 bp 平行骨架并列展示了六种专用位置助手：

- **`position_lanes_frame()`** 将通过 `frame` 传入的六个阅读框（`+1..+3`、`-1..-3`）固定映射到独立轨道；
- **`position_lanes_transcript()`** 让共享 `unit` 列（`transcript_id`）的外显子齐平排在同一转录本行；
- **`position_lanes_group()`** 通过 `by` 按有序分组（`Core` 与 `Accessory`）划分车道区块；
- **`position_lanes_manual()`** 遵守显式 `lane` 列，**`position_follow()`** 让结构域高亮自动贴附到指定特征层，**`position_spread()`** 则在不改 `pos` 的前提下散开密集位点。

{{example:positions-lanes-gallery}}

## 只为部分特征绑定文字标签 {#anchors}

为每条特征赋予唯一 `feature_id` 并命名特征层（`id = ...`）。仅将子集行传给 `geom_feature_label(..., layer = ...)`，即可隐藏拥挤文字而不删去骨架上的任何特征实体。

先挑出需要标注的两条特征编号；完整的三行表仍完整传给特征图层。

{{step:feature-subset-labels:names}}

现在同时绘制两层——中间未标注的特征实体依然完好保留在原区间。

{{example:feature-subset-labels}}

## 控制标签布局与引线 {#placement-policy}

使用 `label_layout_fixed()` 指定精确毫米偏移，或用 `label_layout_repel()` 将密集标签排入无重叠外围列并以 `leader = "elbow"` / `"straight"` 引线相连。高密质粒调优见[阅读密集质粒图谱](circular-density.md)，自定义轮廓见[特征形状](feature-shapes.md)。
