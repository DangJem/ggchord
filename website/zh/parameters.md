第一个示例给两段序列圆弧添加名称。参考表里这两条序列分别叫 A 和 B。假设 A 的标签需要留出 18 mm，B 的标签只需 4 mm。把每个距离与序列名写在一起，以后即使更改序列顺序，布局仍能给相应的圆弧选对距离。后面再用同样的思路设置半径、显示窗口和链向。

## 按名字放置两个标签 {#named-label}

在固定标签布局中，让 A 的名字离骨架 18 mm，B 的名字离骨架 4 mm。在图上找到这两个标签，再分别沿标签找回对应骨架。这两个数控制名字与骨架之间的距离，序列全长和弧的半径都保持原值。

{{example:flex-labels}}

## 为一个或全部参考设置半径 {#scalar}

<span id="recommendation"></span>

| `radius` 的值 | 匹配对象 |
| --- | --- |
| `0.72` | 每条显示的骨架。 |
| `c(B = 0.72)` | 仅将 B 移至半径 0.72。 |
| `c(1, 0.72, 1)` | 将三个显示位置中的第二个向内移动。 |

{{example:flex-radius}}

## 重排参考并覆盖个别实例 {#reorder}

<span id="vector"></span>
<span id="compatibility"></span>

两幅图都把 A、B、C 重排为 B、A、C。左图的命名值仍使 B 向内移动；右图的无名向量改变第二个位置，此时向内移动的是 A。序列布局中支持 `list(source = ..., instance = ...)` 的参数，可以按实例 ID 为某个副本覆盖来源设置。支持按名称传入列表的位置调整使用 `list(default = ..., sequence = ..., instance = ...)`。在这些函数之间复用列表时，要核对相应参数接受的键名。

先看重排后每个位置对应哪条序列。第 2 个位置现在是 A，而按名字找 B 仍然会找到排在第 1 个位置的 B。

{{step:flex-radius-order:order}}

完整代码把两种半径设置加到同一组骨架上。对照两幅图，看看分别是哪条弧向内移动。

{{example:flex-radius-order}}

再看同一条参考序列的两个显示副本。A 全长 100 bp，第一个窗口在 40 结束，只切去了末端；最后一个从 61 开始，只切去了起始端。先核对下表中的两段地址，再观察显示上的变化。

{{step:flex-window-breaks:windows}}

两项设置都只指定最后一个实例。它的截断记号增大到 4 mm，标签移动到局部路径负侧。第一份副本仍使用 2 mm 记号，标签留在正侧。比较两个截断记号时，同时留意区分序列箭头所表示的方向。如果同一个窗口的两端都被裁切，两端都使用该副本的大小。

{{example:flex-window-breaks}}

对于固定特征标签，`side = c("+" = "positive", "-" = "negative")` 可以按生物链选择位置，即使翻转显示方向也按原链匹配。固定序列标签和位点标签可按参考名或实例标识设置；这些标签本身没有特征的生物链。[固定标签布局](../../man/label_layout_fixed.Rd) · [标记截断端点](../../man/geom_seq_break.Rd)

## 将有符号偏移和物理厚度交给相应图层 {#strand}

<span id="genes"></span>
<span id="lists"></span>
<span id="width"></span>

在 R 上，正链基因 15–30 的偏移为 5 mm、厚度为 2 mm；负链基因 55–75 的偏移为 −9 mm、厚度为 5 mm。一个基因图层就能完成这两件事。把记录的偏移列直接传给 `position_offset(offset_mm)` 即可。在同一层上设置 `thickness = c("+" = 2, "-" = 5)`，便可按两种链向分别给定物理厚度。若要按链方向自动选边，可用 `position_lanes_strand()`。

{{example:flex-strand}}

## 参数未生效时核对匹配键 {#invalid-radius}

这里只定义了参考序列 A。把骨架半径的键写成 `"+"` 会使布局报告键未知。为骨架半径命名时应填写参考序列 ID。

{{example:flex-radius-error}}

## 跨坐标系的统一侧向词汇 {#sides}

在所有坐标系中，`side` 均解析为两个规范法向方向（`"positive"` 与 `"negative"`），并提供直观的几何别名：

| 规范侧向 | 水平 `coord_collinear()` | 环形 `coord_chord()` / `coord_circular()` | 竖直 `coord_collinear(axis = "y")` |
| --- | --- | --- | --- |
| `"positive"` | `"above"` / `"top"` | `"outside"` | `"right"` |
| `"negative"` | `"below"` / `"bottom"` | `"inside"` | `"left"` |

## 按参数作用范围选择写法 {#scope}

例如，要保留序列骨架，同时隐藏它们的坐标轴，可添加 `scale_seq_continuous(guide = "none")`。若只想显示 A 的轴，则用 `scale_seq_continuous(guide = guide_seq_axis(sequences = "A"))`。这里调的是整幅图对序列坐标的标示方式。若想移动某个骨架或某个标签，才使用前面按标识匹配的设置。点图的两根轴则各自由常规 x、y 位置标度控制。

<span id="labels"></span>
<span id="check-result"></span>

| 调整 | 作用范围及单位 |
| --- | --- |
| 弧的半径、曲率或角间隔 | 序列布局；适用时按参考名称匹配。 |
| 比对点图的方向和间隔 | 两轴使用各自的顺序；方向为 1 或 −1，间隔用源单位。见[点图轴设置](../../man/layout_dotplot.Rd)。 |
| 固定排布、净距和道间距 | 按[位置调整家族](../../man/position_offset.Rd)中的具体参数核对；物理间隔采用 mm。 |
| 特征颜色或实测信号 | 映射数据列，再配置视觉标度。见[图形组件的分工](layer-grammar.md)。 |

[API 参考](../../man/)在具体参数旁标出支持范围。把一种参数格式用于其他参数前，可查阅接收参数的条目。
