有些生物学问题需要同时观察一条 DNA 分子的正反两条链——例如核对互补寡核苷酸、引物结合位点，或者带有明确 5′ 与 3′ 末端的交错酶切黏性末端。在 `coord_collinear()` 中，`layout_pair()` 会将一条参考序列拆成两条联动平行的轨道来呈现第一条与第二条配对链，同时保持统一的来源坐标体系。

## 准备互补双链与末端极性标注 {#pair-complement}

从一条 18 bp 的 DNA 序列出发。`as_ggchord_residues(..., pair = "complement")` 会将观测到的上链（`pair_member = "first"`）与其 Watson–Crick 互补链（`pair_member = "second"`）一同展开，保留字母大小写与简并碱基。添加 `layout_pair()` 后两条链对称分居骨架轴两侧，`annotation_seq_ends()` 则根据观测到的核酸字母表自动标出反向平行的 5′ 与 3′ 末端。

{{example:collinear-pair-strands}}

留意 EcoRI 酶切事件（`boundary = 7`、`boundary2 = 11`）如何准确落在第一链第 7–8 位与第二链第 11–12 位之间的真实碱基边界上，而不凭空制造残基编号。

## 用 `pair_member` 指派各图层归属 {#pair-member}

一旦在某条参考上启用了 `layout_pair()`，每个单链注释图层（`geom_seq()`、`geom_gene()`、`geom_feature()`、`geom_primer()`、`geom_site()`、`geom_residue()`）都必须通过 `pair_member` 参数或美学映射声明它属于 `"first"`、`"second"` 还是 `"both"`。省略 `pair_member` 会直接报错，避免未指明归属的注释被静默画到错误链上。

你还可以用 `layout_pair(order = c("second", "first"))` 互换上下显示顺序，或在检查错配双链时向 `as_ggchord_residues(..., pair = second_seq, pair_order = "reverse")` 显式传入第二条序列。

> **数据与操作延伸阅读：** 碱基间边界规则（`0..length`）见[坐标、单位与身份](coordinates-identity.md)，双链配对与显示窗口、方向翻转的组合见[序列布局、窗口与分组](multi-sequence-layout.md)。

继续阅读[四基因组共线性案例](case-collinear.md)。
