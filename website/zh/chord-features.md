沿用[骨架图](chord.md)中的 A 和 B。找出各个示意基因的起止坐标，沿箭头阅读方向。

## 先读一条 CDS 记录 {#fields}

一行给出 `accver`、两端均包含的边界和 `strand`。A 的正链基因覆盖 60–75 bp，共 16 个碱基；B 的基因位于 12–20 bp，在负链上。

## 分开两条链的基因 {#lanes}

在 A 上增加一个 65–80 bp 的负链区间，它与同一骨架上的正链区间重叠。`position_feature_by_strand()` 将两个箭头分到骨架旁的不同通道。

{{example:chord-gene-lanes}}

## 对照比对区间阅读基因 {#compare}

连带连接 A 的 20–40 bp 和 B 的 30–50 bp。A 上的基因在连接区间之后，B 上的基因在连接区间之前。直接对照两张表也能读出这一顺序。

{{example:first-features}}

接下来使用相同的区间边界，比较[点连接和区间连接](multi-sequence-links.md)。
