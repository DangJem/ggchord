单序列圆图沿闭合路径展开一条完整参考。先用有注释的 pUC19 质粒，全长 2,686 bp，可直接从随包记录作图。

## 绘制并辨认 pUC19 骨架的方向 {#draw}

参考表提供标识和全长，`geom_seq()` 绘制双线骨架。`coord_circular()` 的默认 `start_angle = 0` 将原点放在十二点钟方向。找到 500 bp 刻度，沿顺时针读出逐渐增大的数值。第 2,686 个碱基与第 1 个相邻。

{{example:puc-backbone}}

## 保持原点位置，叠加注释 {#adapt}

将九条特征记录作为独立图层加入。较长的 AmpR CDS 覆盖 1,626–2,486 bp，另一侧多克隆位点附近聚集了几个短特征。换质粒时，同时更换参考表和特征表，并核对两者的参考标识一致。

{{example:first-circular}}

接着[阅读跨原点特征区间](circular-intervals.md)，也可在[pUC19 完整图](case-circular.md)中查找某条注释。
