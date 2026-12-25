同样是 6 条读段，在物理高度相等的两根轴上，0–8 轴上的峰比 0–16 轴上的峰高一倍。比较峰高之前，先确认每根轴属于哪条轨道。颜色标度回答的是另一个问题：哪些观测应当用同一种颜色表示？

## 为一条轨道设置数值轴 {#one}

请依次运行各段代码。参考表记录来源标识和以碱基为单位的长度。三条教学观测使用同一来源标识，位置从 1 开始计数，数值是该处的读段数。参考表不必包含信号，信号表也不需要轨道标识。

```{.r}
library(ggplot2)
library(ggchord)

ref <- data.frame(seq_id = "A", length = 100)
signal <- data.frame(
  seq_id = "A", pos = c(20, 50, 80), value = c(2, 6, 4), value_unit = "reads"
)
head(signal)

base <- ggchord(ref) +
  geom_seq(aes(seq_id = seq_id, length = length)) +
  coord_collinear()
one <- base + add_track(
  geom_track_line(
    aes(seq_id = seq_id, pos = pos, y = value),
    data = signal, measure = "depth", id = "line"
  ),
  id = "sample", thickness = 12
)
axis8 <- scale_y_continuous(name = "Depth (reads)", limits = c(0, 8))
implicit <- one + axis8
explicit <- one + scale_for(axis8, tracks = "sample")
track_limits(implicit)$limits[[1]]
track_limits(explicit)$limits[[1]]
implicit
```

两次查询都应得到 `c(0, 8)`。两幅图中位置 50 的读数都是 6。添加折线时已选中它所在的轨道，所以可以省略选择器。显式写法则直接指定同一条轨道。两种写法都不修改 `one`。12 mm 是轨道在页面上的厚度，与读段数无关。

## 判断下一条标度会应用到哪里 {#order}

添加标度时就会确定目标。后来添加的图层不会把已绑定的标度移到别处。后加到同一轨道的数值图层也会共用这根轴。

| 刚添加的组件 | 对下一条标度的影响 |
| --- | --- |
| 轨道图层或 `add_track()` | 选中整条轨道。直接添加 `scale_y_continuous()` 要求轨道包含数值高度。 |
| 特征、骨架或普通 ggplot2 图层 | 不写选择器的 `scale_for()` 转而选中该层。此时直接添加轨道 Y 标度没有目标。 |
| 主题、坐标系、标度或局部布局设置 | 保持原有选择。在局部布局中指定其他轨道并不会选中它。 |
| 组件列表 | 从左到右依次应用以上规则。 |

```{.r}
features <- data.frame(seq_id = "A", start = 35, end = 60, type = "CDS")
annotated <- one + geom_feature(
  aes(seq_id = seq_id, start = start, end = end, fill = type),
  data = features, id = "genes"
)
with_axis <- annotated + scale_for(axis8, tracks = "sample")
track_limits(with_axis)$limits[[1]]
```

这里用显式选择器设置了 0–8 的轴。若把 `axis8` 直接加到 `annotated` 上，构建时会报错，因为 ggchord 不会跳过特征层向前寻找轨道。若插入的是主题，则不影响选择。在可复用的绘图函数中，建议明确指定目标名称。

## 区分两条轨道与同轨两层 {#many}

这里用同一条轨道上的点和线显示同一组观测。第二个样本的深度是第一个的两倍。两张表的单位相同，第一条轨道上的两个图层也声明了同一种测量量。

```{.r}
second <- signal
second$value <- 2 * signal$value
pair <- base +
  add_track(
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = value), data = signal, measure = "depth", id = "trace"),
    geom_track_point(aes(seq_id = seq_id, pos = pos, y = value), data = signal, measure = "depth", id = "dots"),
    id = "first", thickness = 12
  ) +
  add_track(
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = value), data = second, measure = "depth", id = "other"),
    id = "second", thickness = 12
  )
axis16 <- scale_y_continuous(name = "Depth (reads)", limits = c(0, 16))
separate <- pair + axis16 + scale_for(axis8, tracks = "first")
together <- pair + scale_for(axis16, tracks = c("first", "second"))
ids <- c("first", "second")
track_limits(separate, tracks = ids)[c("track", "limits")]
track_limits(together, tracks = ids)[c("track", "limits")]
together
```

在 `separate` 中，未写选择器的标度作用于第二条轨道，两条轨道的范围分别为 0–8 和 0–16。两个峰占各自轴长的比例相同。在 `together` 中，两条轨道共用 0–16 的范围。从零点算起，读数为 12 的峰高是读数为 6 的两倍。共同训练标度既不会合并观测，也不会把它们移到同一条轨道上。

不要把读段数与百分比合到同一个数值域中。修改轴标题不能换算单位。比较测量值时，测量定义、单位和变换方式都应一致。轨道 Y 使用不带副轴的连续标度。在分面图中，`by = "panel"` 让所选轨道在各分面内分别训练，默认则为 `by = "shared"`。

## 将视觉标度与数值轴分开 {#visual}

未指定独立作用域时，普通视觉映射按美学通道共同训练。在 `aes()` 外指定的固定填色不参与训练。离散的特征类型与连续的评分不能共用一套填色标度。即使二者来自同一张表，也应分别设置图例。

```{.r}
scores <- data.frame(seq_id = "A", start = 68, end = 90, score = 0.7)
coloured <- annotated +
  scale_for(scale_fill_manual(values = c(CDS = "#187B77")), layers = "genes") +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, fill = score),
    data = scores, id = "confidence"
  ) +
  scale_for(scale_fill_gradient(name = "Score", limits = c(0, 1)))
coloured
```

最后一次调用选中 `confidence`。普通的 `scale_fill_gradient()` 并不表示“仅作用于上一层”，它管理未划入独立作用域的填色映射。局部视觉标度要求每个被选中的图层都有对应映射。用 `layers` 只选轨道中的某一层，用 `tracks` 选择整条轨道的所有图层。在同时包含基因、同源连带和 GC% 轨带的多基因组图中，同样借助 `scale_for(scale_fill_strand(), layers = "genes")`、`scale_for(scale_fill_identity_pct(), layers = "hits")` 与 `scale_for(scale_y_continuous("GC (%)"), tracks = "gc")`，即可让三套标度完全互不干扰。

## 排查冲突 {#diagnose}

连续序列路径的位置轴用 `scale_seq_continuous()`，Grid 的列轴用 `scale_seq_discrete()`。在点阵图中，原生 X 和 Y 标度分别对应两条来源轴，不属于轨道。

对同一轨道再次直接添加 Y 标度时，后一条会替换前一条并给出消息。用 `scale_for()` 包裹的 Y 声明优先于直接添加的声明，与二者的先后次序无关。两条局部 Y 声明的目标重叠会报错；两条局部视觉标度重复指定同一图层的同一通道也会报错。若按图层标识指定轨道 Y，须选全每条目标轨道中的数值层，不能只选点线叠加轨道中的点层。

可用 `track_limits()` 查询连续序列路径图的数值范围。多条轨道并存时，请指定轨道标识；`status = "unknown"` 表示测量信息不完整。排查问题时，可试用 `diagnose_ggchord(with_axis)` 并查看 `ggplot_build(with_axis)` 的消息。仅检查源数据无法确定图例能否放下。

## 组合视图时保留各自的数值轴 {#fusion}

先在各子图内设置轨道 Y，再组合视图。Fusion 根节点不会继承某张子图最后选中的轨道。下面的选择器把面板路径与图层标识配对，所以两个视图可使用同名图层。各视图保留自己的轨道数值范围。

```{.r}
targets <- data.frame(layer_id = c("genes", "genes"))
targets$panel_path <- I(list("left", "right"))
views <- ggchord_fusion(list(left = with_axis, right = annotated)) +
  scale_for(scale_fill_manual(values = c(CDS = "#187B77")), layers = targets)
```

这里共享的是视觉标度而非数值轴。空路径用于选择根节点连接。若不写选择器，根节点的局部标度可选中当前根连接，不能选中子图轨道。收集图例只改变图例的放置方式，不能证明单位兼容。另见[轨道几何](tracks.md)和[两套填色图例](styling.md#styles)。
