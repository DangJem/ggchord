先画出需要的完整特征集合，再选择要印出的名称。本例保留 pUC19 上九个特征的布局，只给两个 CDS 加标签。

## 决定特征图形的通道 {#placement}

添加文字前先观察原点附近的特征簇。特征层上的位置调整按毫米分开重叠图形。各特征在环上的位置仍取决于参考标识和碱基坐标。

{{example:first-circular}}

## 将两个标签绑定到已排好的特征 {#anchors}

保留随包数据中的 `feature_id` 列，并为特征层命名。每个标签通过这个标识找到对应的特征。标签数据选出两个 CDS，在 `anchor_layer` 中指定特征层。标签依照已排好位置的箭头身份和锚点定位；另外七个特征虽然未进入标签数据，仍参与排布。

{{example:feature-subset-labels}}

## 选择文字可放置的区域 {#placement-policy}

少量短标签且偏移已知时，可以用 `layout_label_fixed()` 固定放置。较长标签可用 `layout_label_repel()` 寻找空间。此处的圈外分栏使 lacZα 和 AmpR 名称避开短特征。在标签层设置 `leader` 及线型，引线即可指回同一特征。可结合[密集图谱](circular-density.md)比较导出尺寸下的可用空间。

接着为同一条参考[添加定量轨道](tracks.md)。
