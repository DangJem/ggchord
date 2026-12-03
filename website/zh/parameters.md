单值设置可以作用于全部参考；具名值可在重排后继续匹配同一登录号。先查明参数的匹配规则和单位。半径是比例，角间隔用度数，物理偏移用毫米。

## 只移动一个标签 {#named-label}

参考序列 A、B 的骨架半径保持相同。将 A 的固定标签偏移设为 18 mm，比较该标签与骨架的距离及 B 的默认距离。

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

两幅图都把 A、B、C 重排为 B、A、C。左图的命名值仍使 B 向内移动；右图的无名向量改变第二个位置，此时向内移动的是 A。若某设置支持 `list(source = ..., instance = ...)`，可以按显示实例的确切 ID 覆盖该副本的来源设置。

{{example:flex-radius-order}}

## 将有符号偏移和物理厚度交给相应图层 {#strand}

<span id="genes"></span>
<span id="lists"></span>
<span id="width"></span>

在 R 上，正链基因 15–30 的偏移为 5 mm、厚度为 2 mm；反链基因 55–75 的偏移为 −9 mm、厚度为 5 mm。通过 `position_feature_offset()` 将带正负号的偏移映射到 `position_offset`。若要按链方向自动选边，可用 `position_feature_by_strand()`。

{{example:flex-strand}}

## 参数未生效时核对匹配键 {#invalid-radius}

这里只定义了参考序列 A。把骨架半径的键写成 `"+"` 会使布局报告键未知。为骨架半径命名时应填写参考序列 ID。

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
