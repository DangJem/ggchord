单值设置可以作用于全部参考；具名值可在重排后继续匹配同一登录号。先查明参数的匹配规则和单位。半径是比例，角间隔用度数，物理偏移用毫米。

## 只移动一个标签 {#named-label}

两条基因组采用相同的骨架半径。只为 MT108731.1 设置 18 mm 的固定标签偏移，再对照两个标签到各自骨架的距离。

{{example:flex-labels}}

## 为一个或全部参考设置半径 {#scalar}

<span id="recommendation"></span>

| `radius` 的值 | 匹配对象 |
| --- | --- |
| `0.72` | 所有显示骨架。 |
| `c("MT118296.1" = 0.72)` | 指定参考，其余骨架仍用常规半径。 |
| `c(1, 0.72, 1, 1)` | 四个排列位置中的第二个改变。 |

{{example:flex-radius}}

## 重排参考并覆盖个别实例 {#reorder}

<span id="vector"></span>
<span id="compatibility"></span>

两个面板采用同一套新顺序。具名半径跟随 MT118296.1，无名向量则匹配第二个位置，现在那里是 MT108731.1。接受 `list(source = ..., instance = ...)` 的参数可以先按来源设置，再按精确实例 ID 覆盖某个显示副本。该副本优先使用实例值。

{{example:flex-radius-order}}

## 将有符号偏移和物理厚度交给相应图层 {#strand}

<span id="genes"></span>
<span id="lists"></span>
<span id="width"></span>

脚本读取各条 CDS 的链向并计算毫米偏移列。在 OR222515.1 上，正链和负链记录分别取 5 和 −9 mm。两层在 `position_feature_offset()` 中使用映射的 `position_offset`，并分别设置固定厚度。若要由链向自动决定放置的一侧，可用 `position_feature_by_strand()`。

{{example:flex-strand}}

## 参数未生效时核对匹配键 {#invalid-radius}

骨架按参考标识匹配。这个半径示例中的链符号被当作参考标识，因此布局报告存在未知键。遇到这种情况应先与选中的参考名逐项核对。

{{example:flex-radius-error}}

## 按参数作用范围选择写法 {#scope}

<span id="labels"></span>
<span id="check-result"></span>

| 调整 | 作用范围及单位 |
| --- | --- |
| 弧的半径、曲率或角间隔 | 序列布局；适用时按参考名称匹配。 |
| 比对点图的方向和间隔 | 两轴使用各自的顺序；方向为 1 或 −1，间隔用源单位。见[点图轴设置](../../man/layout_dotplot.Rd)。 |
| 固定排布、净距和道间距 | 按[位置调整家族](../../man/position_feature_offset.Rd)中的具体参数核对；物理间隔采用 mm。 |
| 特征颜色或实测信号 | 映射数据列，再配置视觉标度。见[图形组件的分工](layer-grammar.md)。 |

[API 参考](reference.md)在具体参数旁标出支持范围。把一种参数格式用于其他参数前，可查阅接收参数的条目。
