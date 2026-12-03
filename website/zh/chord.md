从两条示意序列开始。每条弧上的刻度表示一条参考序列的位置。

## 把两条参考序列放到圆周上 {#backbones}

参考表给出 A（100 bp）和 B（80 bp）的全长。`geom_seq()` 画出骨架，`coord_chord()` 将其排成弧。A 占据的弧长更大。

{{example:first-backbones}}

在两条弧上分别找到 40 bp。它位于 B 的中点附近，在 A 上还没到中点。这一对照用到了两条参考的完整长度。

## 追踪一对区间 {#draw}

沿连带两条边找到它在 A 和 B 上的落点。A 端为 20–40 bp，B 端为 30–50 bp，与连接表中唯一的一行对应。

{{example:first-chord}}

## 定位一段编码区间 {#features}

保留连带，在 A 的 60–75 bp 加入正链基因，在 B 的 12–20 bp 加入负链基因。比较两个箭头的朝向，沿同一骨架的刻度读取基因边界。[阅读基因图层](chord-features.md)。

{{example:first-features}}

## 换用自己的参考序列 {#adapt}

提供 `accver` 和采用相同单位的完整 `length`，再按同一标识选取观测，包括原有的版本后缀。[数据表](data.md)并列展示这些字段。接着看[链向与基因位置](chord-features.md)。
