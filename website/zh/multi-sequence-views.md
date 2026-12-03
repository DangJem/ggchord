比较 A 上的 20–40 bp 和 B 上的 30–50 bp。四个面板共用同一张连接表，各幅图的独立示例也都能单独运行。

## 按问题选择视图 {#comparison}

先定位端点，再比较形状。圆弧便于总览，平行行便于阅读区间顺序，辐条便于追踪多条参考之间的关系，双列便于区分查询和目标角色。

{{example:guide-four-views}}

### 用圆弧总览关系 {#chord}

沿带边从 B 的 30–50 bp 回到 A 的 20–40 bp。A 所在的长弧继续延伸到 100 bp。[阅读弧线坐标](chord.md)。

{{example:views-chord}}

### 用平行行读取顺序与距离 {#collinear}

两行均从左侧开始。同为 21 bp 的区间在较短的 B 行上占比更大。[再添加一对区间](collinear.md#adapt)。

{{example:views-collinear}}

### 沿辐条追踪关系 {#radial}

两条参考均从中心开口向外延伸。先比较方向箭头，再沿各辐条读取区间。[加入另一根辐条](radial-synteny.md#adapt)。

{{example:views-radial}}

### 用双列区分两端角色 {#sankey}

在左列找到 A，在右列找到 B。其他副本仍可用于不同的端点角色。[比较两条连带](sankey.md#adapt)，或[用四个坐标画线段](dotplot.md)。
