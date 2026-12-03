先观察一对重叠基因，再在同一个 100 bp 教学圆环上试画三个特征区间。三个图形可以一起排布，只给其中两个加上名称。

## 决定特征图形的通道 {#placement}

找到 32–40 bp 的重叠区间。基因层的位置调整以毫米为单位分开这两条箭头，两端仍指向原来的碱基。

{{example:first-circular}}

## 将两个标签绑定到已排好的特征 {#anchors}

给每个区间一个 `feature_id`，并为特征层命名。标签层只取第 1 和第 3 行，再用 `anchor_layer` 指向该特征层。中间的区间仍参与排布，只有两端的区间显示名称。

{{example:feature-subset-labels}}

## 选择文字可放置的区域 {#placement-policy}

位置已知时，可用 `layout_label_fixed()` 指定偏移。本例用 `layout_label_repel()` 将两个名称排在圈外的文字列内。沿引线可找到各自的特征。标签层的 `leader` 和线型参数控制引线的显示。可在[密集图谱](circular-density.md)中比较相同设置在出版尺寸下的效果。

接着为同一条参考[添加定量轨道](tracks.md)。
