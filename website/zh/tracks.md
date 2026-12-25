特征图层回答生物学元件“在哪里”，定量轨带则回答该区段“测得了多少”——这套语法在共线性图（`coord_collinear()`）、弦图（`coord_chord()`）、单环与多环圆图（`coord_circular()`）、辐条图（`coord_spokes()`）以及字符网格（`coord_grid()`）中完全通用。

先从一条极简的 99 bp 序列 R 起步，将其均分为三个 33 bp 窗口并赋值为 `2`、`6`、`4`，看同一张数据表如何驱动柱状轨带、同带折线叠加与环形轨带，再拓展到其余五种轨带几何。

## 读取单条柱状轨带的跨度与高度 {#domain}

三个窗口中点分别为 17、50 与 83 bp，`span` 指定每根柱沿序列标尺覆盖的精确宽度。中间柱覆盖 34–66 bp，在信号纵轴上达到 `6`。

{{example:gc-bars}}

每根柱表示整个窗口的汇总测值，而不代表窗口内每个碱基各自独立测量。除 `geom_track_col()` 与 `geom_track_line()` 外，`ggchord` 还提供 `geom_track_point()`、`geom_track_path()`、`geom_track_step()`、`geom_track_bar()`、`geom_track_area()`、`geom_track_tile()` 与 `geom_track_interval()`，统一运行在 `layout_track()` 或 `add_track()` 声明的轨带中。

## 在同一轨带中叠加多种几何 {#shared-band}

借助 `add_track()`，`geom_track_col()` 与 `geom_track_line()` 共享同一轨带和 `0–8` 纵轴。

{{example:gc-shared-band}}

只需将坐标系改为 `coord_circular()`，相同的柱形、折线与 `0–8` 纵轴便立刻环绕到圆周上。

{{example:circular-gc-overlay}}

## 对照条形、阶梯、路径、色块与区间轨带 {#track-gallery}

另外五种专用轨带几何覆盖基线偏差、阶梯曲线、连续路径、热图色带与区间带：

- **`geom_track_bar(stat = "identity", baseline = ...)`**——相对基线（如 50% GC）向上或向下延伸的条形。
- **`geom_track_step()`** 与 **`geom_track_path()`**——分段阶梯曲线与连续轨迹线。
- **`geom_track_tile()`**——紧凑的离散或连续热图色块带。
- **`geom_track_interval()`**——在定量轨带车道内绘制带注释的区间色带。

每条轨带独立设定 `side`、`order`、`thickness`（mm）与 `gap`，并用 `scale_for()` 隔离纵轴或填充标度。

{{example:tracks-all-geoms}}

## 将物理厚度与数据数值分开 {#units}

`thickness = 12` 仅在页面上预留 12 mm 的垂直空间，数据大小始终由轨带纵轴标度（`scale_y_continuous()` 或 `scale_for(..., tracks = ...)`，见[标度作用域](scale-scope.md)）决定。若要直接从特征区间计算分箱覆盖比例或 `after_stat(mean_depth)`，可将柱形或面积轨带层与 `stat_coverage(binwidth = ...)` 搭配使用。

面积轨带与柱形轨带默认锚定到 `baseline = 0`。如果显式设定的 Y 轴 `limits` 不包含基线（例如 `baseline = 0` 却设置 `limits = c(30, 70)`），`ggchord` 会主动报错，提醒你在 `limits` 中包含 `0` 或显式设定 `baseline = 50`，避免静默截断基线。外部信号读取见[读取信号与窗口统计](import-signals.md)；多环与网格轨带见[多环环形比较](circular-rings.md)和[网格上的轨带、切点与弧线](grid-annotations.md)。
