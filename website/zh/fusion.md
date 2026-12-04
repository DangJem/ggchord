总览和详图可能需要不同的坐标系。先制作两张各自可画出的图，再分别命名，后续图层即可准确指定目标面板。

## 并排放置两张独立视图 {#draw}

将示意参考 A（100 bp）画成圆，将 B（80 bp）画成竖排骨架。`ggchord_fusion()` 接收具名视图，`layout_fusion_grid()` 将两幅图并排放置。

{{example:fusion-panels}}

## 有来源记录时添加对应关系 {#adapt}

一对区间连接圆形面板中 A 的 20–40 bp 和竖排面板中 B 的 30–50 bp。把连带放在 Fusion 组合根部，在映射中指定两端的子视图。

{{example:first-fusion}}

分别核对两端的参考号。这里 A 与 B 是不同参考，这条带表达的是两个区间配对。名为 `detail` 的面板画的是 B；真正放大 A 的一段时，总览与详图应指向同一参考区间。

## 选择下一步操作 {#shared-guides}

要调整空间、颜色和图例，可看[面板排列与共享图例](fusion-panels-guides.md)。生物学端点详见[跨面板源区间连接](fusion-source-links.md)。同一源窗口的两种显示尺度可看[自动放大与手工对应](fusion-magnification.md)。
