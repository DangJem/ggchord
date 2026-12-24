基因注释告诉你某个位置上有什么，定量轨道则告诉你在那里量到了多少——无论是在平行行（`coord_collinear()`）、圆弧（`coord_chord()`）、单环或同心多环（`coord_circular()`），还是在字符比对网格（`coord_grid()`）上方。

把 99 bp 的参考序列 R 分成三个等长窗口，依次记下 2、6、4 个任意单位。每项测量都需要位置（哪 33 个碱基？）和值（有多高？）。下面用同样三行记录先画柱子，再在同一轨带中叠加折线，最后将整条轨道绕到圆环上。

## 读出柱的跨度与高度 {#domain}

三个窗口的中点分别为 17、50 和 83 bp。每根柱覆盖 `span` 给出的宽度，高度取该窗口的信号值。中间的柱覆盖 34–66 bp，在信号轴上高达 6 个单位。

{{example:gc-bars}}

试着从图上还原中间那行记录：沿序列读柱子左右两边的位置，再对着数值轴读柱顶的高度。6 是为整个窗口给出的一次测量值。柱子占据这段宽度，并不能说明窗口内每个碱基都单独测得了 6。

除 `geom_track_col()` 和 `geom_track_line()` 外，轨道家族还包括 `geom_track_point()`、`geom_track_path()`、`geom_track_step()`、`geom_track_bar()`、`geom_track_area()`、`geom_track_tile()` 和 `geom_track_interval()`，均通过 `layout_track()` 或 `add_track()` 排入轨带。

## 在同一轨带叠加相同的值 {#shared-band}

用 `add_track()` 将柱和线画在同一轨带，折线在窗口中点经过各柱顶。沿共同的 0–8 刻度，可以读出从 2 升至 6、再降至 4 的变化。在下方圆环上可找到相同的起伏。

{{example:gc-shared-band}}

直线图便于并排比较三根柱高。换用 `coord_circular()` 后，可以看清同样的窗口在圆形分子上各占哪一段。在原点对面、约 50 bp 处找最高的扇形柱；折线和柱仍共用 0–8 的数值标度。

{{example:circular-gc-overlay}}

## 对比 bar、step、path、tile 与 interval 轨带几何 {#track-gallery}

除 `geom_track_col()`、`geom_track_line()`、`geom_track_point()` 与 `geom_track_area()` 外，还有五类专用轨带几何可在任意参考骨架上下叠放多重视觉编码：

- **`geom_track_bar(stat = "identity", baseline = ...)`** — 带基线的有向柱条，突出正负偏离（例如相对 50% 的 GC% 波动）。
- **`geom_track_step()`** 与 **`geom_track_path()`** — 阶梯折线与连续轨迹线。
- **`geom_track_tile()`** — 映射至 `fill` 的紧凑离散或连续热图色带。
- **`geom_track_interval()`** — 沿定量轨带展示的注释跨度色条。

每条轨带都独立声明 `side`、`order`、`thickness`（毫米）与 `gap`，并通过 `scale_for(..., tracks = ...)` 或 `scale_for(..., layers = ...)` 独立限定自身的 Y 轴或填充标度。

{{example:tracks-all-geoms}}

## 区分轨带厚度和测量值 {#units}

圆图示例为轨带预留 12 mm。加厚轨带后，每个信号单位在纸面上占据更多空间，而 Y 轴数值范围仍由 `scale_y_continuous()` 或 `scale_for()` 规则控制（见[标度作用域](scale-scope.md)）。要读取实测信号文件，参阅[读取 bedGraph 或 BigWig 文件](import-signals.md)；多环圆图或网格上的轨带用法见[多环环形比较](circular-rings.md)与[网格上的轨带、切点与弧线](grid-annotations.md)。
