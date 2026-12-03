总览和详图可能需要不同的坐标系。先制作两张各自可画出的图，再分别命名，后续图层即可准确指定目标面板。

## 并排放置两张独立视图 {#draw}

圆形总览显示完整的 MT108731.1 噬菌体。竖排面板同时显示 MT108731.1 和 MT118296.1，各自保留完整长度。`ggchord_fusion()` 接收具名子图，`layout_fusion_grid()` 将它们排成两列，间隔 3 mm。

{{example:fusion-panels}}

## 有来源记录时添加对应关系 {#adapt}

圆形总览中的基因组与竖排面板中的另一条噬菌体有一条实测 HSP。把连带加入 Fusion 根部，在映射中选定面板后，就可把两段源区间投影到各自面板中。观察第二幅图新增的连带，子图仍使用各自的局部坐标。

{{example:first-fusion}}

## 选择下一步操作 {#shared-guides}

要调整空间、颜色和图例，可看[面板排列与共享图例](fusion-panels-guides.md)。生物学端点详见[跨面板源区间连接](fusion-source-links.md)。同一源窗口的两种显示尺度可看[自动放大与手工对应](fusion-magnification.md)。
