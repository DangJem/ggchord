特征表提供来源位置。`geom_feature()` 解释这些位置并绘制注释。`shape_spec()` 描述轮廓。更改形状会保留记录中的坐标。

## 选择预设 {#feature-shape-presets}

定向区间可使用 `shape_spec("arrow_block")` 绘制带主体和肩部的箭头。[预设目录](../../man/shape_spec.Rd)列出了区间轮廓以及与位点、切口图层共用的预设。请按最终输出尺寸选择清晰可辨的主体和端部。

| 预设 | 轮廓 | 适用位置 |
| --- | --- | --- |
| `block` | 平端区间或锚定方块 | 区间、位点、切口 |
| `arrow_block` | 矩形主体连接带肩部的三角形箭头 | 区间 |
| `arrow_flush` | 矩形主体连接与主体等宽的三角形箭头 | 区间 |
| `triangle` | 覆盖整个区间的三角形 | 区间 |
| `arrow` | 细线主体连接三角形箭头 | 区间、位点、切口 |
| `chevron` | 三角形头部与凹口尾部 | 区间 |
| `capped_line` | 两端有端帽的细线 | 区间 |
| `circle`、`diamond` | 居中的圆形或菱形 | 区间、位点、切口 |
| `lollipop` | 杆与圆形头部 | 区间、位点、切口 |
| `tick` | 垂直于骨架的短线 | 区间、位点、切口 |

## 设置头部、主体和尾部 {#parts}

需要独立控制三部分时，从 `shape_spec("prototype")` 开始。尺寸以毫米为单位。短区间可能限制可见箭头的长度。想用中点标出极短区间时，可选择 `circle` 预设，并在数据中保留两个来源端点。

箭头的 `head_length` 沿参考方向测量，`head_width` 垂直于参考方向。要给原型配置凹口尾部，可设置 `body_shape = "block"`、`head_shape = "triangle"` 和 `tail_shape = "notch"`。预设只接受其已有部件的参数。端部长度可调时，可用 `short_span = "shrink"`、`"block"` 或 `"error"` 决定如何处理短区间。

## 让同一形状适配不同位置 {#locations}

区间有起点和终点。位点对应一个残基位置。切口是指定链上的碱基间边界。圆点、方块和菱形可用于多种位置。位置和链向约定见[特征和位点](annotations.md)。

## 对比内建预设、`shape_part()` 分部着色与 `geom_seq_region()` {#shape-gallery}

当单一纯色填充不足以传达结构层次时，可向 `shape_spec()` 的 `head` 与 `body` 参数传入 **`shape_part()`** 对象，为特征箭身与箭头尖端分别指定颜色与描边（例如凸显催化结构域或启动子尖端）。再配合 **`geom_seq_region()`**，可在序列骨架后方铺设柔和半透明的区段高亮带。

{{example:feature-shapes-parts}}

## 将类别映射到形状 {#mapping}

下面用一条示意参考绘制定向特征和区域。用 `aes(shape = kind)` 映射类别，再用 `scale_shape_manual()` 为每一类指定轮廓。图层显式指定的固定形状优先。

```r
library(ggplot2)
library(ggchord)

reference <- data.frame(seq_id = "A", length = 100, seq_unit = "bp")
features <- data.frame(
  seq_id = "A", start = c(15, 62), end = c(45, 81),
  strand = c("+", "."), kind = c("Coding", "Region")
)

ggchord(reference) +
  geom_seq(aes(seq_id = seq_id, length = length)) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, shape = kind, fill = kind),
    data = features
  ) +
  scale_shape_manual(values = c(Coding = "arrow_block", Region = "block")) +
  coord_collinear()
```

数据符合 `geom_gene()` 或 `geom_primer()` 的位置约定时，可以复用同一形状。若需独立于周围区间标出一个位点，使用 `geom_site()`。
