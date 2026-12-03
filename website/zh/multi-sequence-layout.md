确定源参考之后再选择排列方式。对照同一条原始 HSP，观察改变显示环境产生的效果。

## 翻转一条参考的显示方向 {#direction}

先在平行骨架上找到三条比对。把 MT118296.1 移到上方，再按参考标识把 MT108731.1 的显示方向设为 −1。长行移到下方且箭头向左，源文件中的区间坐标与生物学链向仍保持原值。

{{example:order-orientation}}

在弦图中，用 `layout_sequences()` 设置 `radius`、`curvature` 和 `angular_gap`。减小半径会将骨架移向内侧，调整角间隔会改变相邻参考间的空隙。对照[按名称指定半径的例子](parameters.md#scalar)，一次观察一个变化。

## 用等长的行比较区间占比 {#length}

使用 `length_mode = "equal"` 后，两行的显示宽度相同，但末端刻度仍分别为 64,323 和 32,090 bp。最长 HSP 在目标序列中占据的比例更大。需要比较序列本身的长度时，可回到按原长度比例绘制的图。

{{example:layout-equal}}

## 选定接收连接的参考副本 {#instances}

名为 `top` 和 `bottom` 的窗口都显示 MT108731.1。`qinstance` 和 `sinstance` 把第一条匹配分配给上方副本，另外两条较短匹配分配给下方副本。中间一行只显示一次 MT118296.1。这样能逐一找到三条记录，数据行也没有重复。

{{example:layout-instances}}

可用[共线性坐标](collinear.md)沿各行比较基因顺序与比对区间，也可查阅[坐标与身份](coordinates-identity.md)了解窗口和实例。
