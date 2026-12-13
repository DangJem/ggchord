示例比较两条序列，A 长 100 bp，B 长 80 bp。它们之间有一条匹配，连接 A 的第 20–40 位和 B 的第 30–50 位。接下来把 B 放在 A 上方，再将 A 反向摆放。画完后重新找到 A 的第 20–40 位，就能看到它在画面上的位置随布局移动，匹配表里的坐标仍然相同。

## 翻转一条参考的显示方向 {#direction}

将 B 移到最上方，并按名称反转 A。A 上的箭头现在朝左，连带仍连接 A 的 20–40 bp 和 B 的 30–50 bp。

{{example:order-orientation}}

在弦图中，用 `layout_sequences()` 设置 `radius`、`curvature` 和 `angular_gap`。减小半径会将骨架移向内侧，调整角间隔会改变相邻参考间的空隙。对照[按名称指定半径的例子](parameters.md#scalar)，一次观察一个变化。

## 用等长的行比较区间占比 {#length}

设置 `length_mode = "equal"` 后，两行的显示宽度相同。端点刻度仍给出各自的全长 100 和 80 bp。21 bp 的区间在 B 这一行所占的比例更大。

{{example:layout-equal}}

这里要分清占比与实际距离。同为 21 bp，在 A 中约占五分之一，在 B 中约占四分之一。两行画得一样长以后，比较碱基数时要读取各行的坐标刻度。

## 选定接收连接的参考副本 {#instances}

`top` 和 `bottom` 两个窗口都显示 A，中间行显示 B。两行连接数据直接给出 `instance_id` 与 `instance_id2`，一条带从上方连向中间，另一条从下方连向中间。

绘图前先读两对实例标识。上方和下方的 A 各与中间的 B 相连一次，由此就能预判两条带分别会落到哪一行。

{{step:layout-instances:addresses}}

现在把这些实例标识分别交给布局和连接层。沿每条带就能找到它指定的副本。

{{example:layout-instances}}

可用[共线性坐标](collinear.md)沿各行比较基因顺序与比对区间，也可查阅[坐标与身份](coordinates-identity.md)了解窗口和实例。
