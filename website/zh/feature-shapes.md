特征表声明观测落在*什么坐标*，`shape_spec()` 决定 `geom_feature()` 在那里画出*什么轮廓*。更换形状预设或分别美化箭头各部分，都不会改动底层生物学坐标。

## 内置形状预设 {#feature-shape-presets}

使用 `shape_spec("arrow_block")` 绘制带肩部的经典基因箭头，或按最终印刷尺寸从[预设目录](../../man/shape_spec.Rd)选用其他轮廓：

| 预设名 | 可见轮廓 | 支持位置类型 |
| --- | --- | --- |
| `block` | 平头矩形区间或锚定方块 | 区间、位点、切口 |
| `arrow_block` | 矩形箭身配带肩三角箭头 | 区间 |
| `arrow_flush` | 矩形箭身配齐平三角箭头 | 区间 |
| `triangle` | 占满整段跨度的三角形 | 区间 |
| `arrow` | 细线箭身配三角箭头 | 区间、位点、切口 |
| `chevron` | 尖头配燕尾缺口 | 区间 |
| `capped_line` | 两端带帽细线段 | 区间 |
| `circle`、`diamond` | 居中圆点或菱形 | 区间、位点、切口 |
| `lollipop` | 细茎配圆形头部 | 区间、位点、切口 |
| `tick` | 垂直于骨架的短刻度线 | 区间、位点、切口 |

## 按毫米定制头、身、尾尺寸 {#parts}

需要独立调节 `body_shape`、`head_shape` 与 `tail_shape` 时，从 `shape_spec("prototype")` 起步（`head_length` 沿序列方向，`head_width` 垂直序列方向，单位均为毫米）。当区间短于设定箭头长度时，用 `short_span = "shrink"`、`"block"` 或 `"error"` 明确降级策略。

## 在区间、位点与切口间复用预设 {#locations}

区间带有 `start..end`，位点带有单个残基 `pos`，切口带有碱基间边界（`0..L`）。`block`、`circle`、`diamond`、`lollipop` 与 `tick` 等轮廓可一致地用于三类位置（见[特征排布与标签绑定](annotations.md)）。

## 用 `shape_part()` 分部着色与 `geom_seq_region()` 高亮区段 {#shape-gallery}

在 `shape_spec()` 中向 `head` 和 `body` 传入 **`shape_part()`**，即可分别为箭头尖端与箭身着色，便于区分催化末端或启动子方向。配合 **`geom_seq_region()`** 还可在骨架底层铺设柔和的区段高亮背景带。

{{example:feature-shapes-parts}}

## 将离散类别映射到形状 {#mapping}

在 `aes(shape = kind)` 中映射分类列，再用 `scale_shape_manual()` 指定各组轮廓。在 `aes()` 之外写入固定 `shape = ...` 会覆盖映射，优先级与标准 `ggplot2` 一致。

```r
library(ggplot2)
library(ggchord)

reference <- data.frame(seq_id = "A", length = 100, domain_type = "cell")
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

同一套 `shape_spec()` 语法同样适用于 `geom_gene()`、`geom_primer()` 与 `geom_site()`。
