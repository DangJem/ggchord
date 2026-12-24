特征排布与标签绑定在弦图、共线性图、辐条图、桑基图和环形图中的工作方式完全一致。当注释彼此拥挤时，需要分开处理两个决定：特征图形应当放在哪条通道，才能看清各自的跨度；以及图上哪些特征真正需要显示标签。下文以环形骨架为例演示这两步，同一套 `position_*()` 与 `label_*()` 规则可直接迁移到其他所有序列路径坐标系。

## 决定特征图形的通道 {#placement}

找到 32–40 bp 的重叠区间。基因层的位置调整以毫米为单位分开这两条箭头，同时保持来源坐标不变。ggchord 为不同排布任务提供了一组 `position_*()` 辅助函数：

| 位置调整函数 | 用途 |
| --- | --- |
| `position_offset()` / `position_follow()` | 按毫米设置固定或数据驱动的有符号偏移，或跟随另一个具名图层 |
| `position_lanes()` / `position_lanes_group()` / `position_lanes_manual()` | 将重叠区间自动、按组或按显式通道编号排入互不重叠的通道 |
| `position_lanes_strand()` / `position_lanes_transcript()` / `position_lanes_frame()` | 按生物链向、转录本标识或读码框分隔特征 |
| `position_spread()` / `position_offset_ends()` | 沿路径疏散重叠的位点或切口记号，或偏移起止端点锚点 |

{{example:first-circular}}

## 对比阅读框、转录本、分组、手工与跟随式定位 {#lane-gallery}

下方四行对照图在四条相同的 1,200 bp 骨架上并排展示了五类专用 `position_*()` 辅助函数：

- **`position_lanes_frame()`** 将六个阅读框（`+1..+3` 与 `-1..-3`）的编码区间稳妥排布到固定阅读框泳道上。
- **`position_lanes_transcript()`** 将共享同一 `position_unit`（`transcript_id`）的全部外显子保持在同一水平转录本行中。
- **`position_lanes_group()`** 按有序分组（如 `Core` 与 `Accessory`）将重叠特征拆分为独立道组。
- **`position_lanes_manual()`** 严格遵照显式数值 `position_lane`，**`position_follow()`** 将二级结构域标记锁定在指定特征层的最终解析位置上，而 **`position_spread()`** 在不改变来源坐标的前提下将密集点位优雅散开。

{{example:positions-lanes-gallery}}

## 将两个标签绑定到已排好的特征 {#anchors}

给每个区间一个 `feature_id`，并为特征层命名。标签层只取第 1 和第 3 行，再用 `layer` 指向该特征层。中间的区间仍参与排布，只有两端的区间显示名称。

先选出需要标名字的两个区间。文字层只接收下方打印的两个标识；绘制特征的层仍然接收完整的三行。

{{step:feature-subset-labels:names}}

现在绘制这两个图层。检查中间特征：名称没有画出，代表区间的形状仍然保留。

{{example:feature-subset-labels}}

看看中间那块没有文字的形状：它依然占据原来的区间。如果在画特征的时候就删掉这一行，读图的人便看不到这条观测。形状层用全表、文字层只用需要标注的行，就能减少名字，同时保留所观察到的全部特征。

## 选择文字可放置的区域 {#placement-policy}

位置已知时，可用 `label_fixed()` 以毫米指定偏移。本例用 `label_repel()` 将两个名称排在圈外的文字列内。沿引线可找到各自的特征。标签层的 `leader` 和线型参数控制引线的显示。质粒级密集排布调优见[密集环形图](circular-density.md)，自定义轮廓见[特征几何](feature-shapes.md)，定量环带与面板轨带见[定量轨道](tracks.md)。
