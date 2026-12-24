某些生物学问题需要同时检视一条 DNA 分子的两条互补链——例如核对互补寡核苷酸、引物结合位点，或带有显式 5′ 和 3′ 端的交错限制性酶切黏性末端。在 `coord_collinear()` 中，`layout_pair()` 会把一条参考序列拆分为平行的第一链与第二链双轨，同时保持同一套源坐标系。

## 准备互补双链与 5′/3′ 极性标注 {#pair-complement}

从一条 18 bp DNA 序列开始。`as_ggchord_residues(..., pair = "complement")` 会将观测顶链（`pair_member = "first"`）与其 Watson–Crick 互补链（`pair_member = "second"`）一同展开，保留大小写与简并碱基。由于 `as_ggchord_residues()` 返回规范残基表（`ggchord_residue_df`），`geom_residue(data = bases, inherit.aes = FALSE)` 会自动识别 `seq_id`、`pos`、`letter`、`alphabet` 与 `pair_member`。加上 `layout_pair()` 即可将两条链对称排布，`annotation_seq_ends()` 则根据核酸字母表自动标出反向平行的 5′ 与 3′ 端。

{{example:collinear-pair-strands}}

留意 EcoRI 酶切事件（`boundary = 7`、`boundary2 = 11`）：它精准落在第一链第 7–8 碱基之间与第二链第 11–12 碱基之间的碱基间边界上，不虚构任何人工残基位置。

## 用 `pair_member` 明确各图层的链归属 {#pair-member}

对参考序列启用 `layout_pair()` 后，骨架层与注释层遵循清晰一致的归属规则：

- **骨架图层（`geom_seq()` / `geom_seq_arrow()`）** 省略 `pair_member` 时默认同时绘制**两条**配对链（如只需一条可显式传 `pair_member = "first"` 或 `"second"`；像上例那样只显示残基格时则用 `shape = "none"`）。
- **单链注释图层（`geom_gene()`、`geom_feature()`、`geom_primer()`、`geom_site()`、`geom_residue()`）** 必须通过 `pair_member` 参数或美学映射说明每条记录属于 `"first"`、`"second"` 还是 `"both"`（`as_ggchord_residues(..., pair = "complement")` 已自动携带该映射）。省略 `pair_member` 且未映射归属时将直接报错，杜绝把特征静默画到错误链上。

你还可以用 `layout_pair(order = c("second", "first"))` 交换上下展示顺序，或在检查错配双链时通过 `as_ggchord_residues(..., pair = second_seq, pair_order = "reverse")` 显式传入第二条序列。

> **数据与操作延伸阅读：** 碱基间边界规则（`0..length`）见[坐标、单位与标识](coordinates-identity.md)，双链与显示窗口/方向翻转的组合见[序列排布、窗口与分组](multi-sequence-layout.md)。

下一节：在[竖向排布、对齐锚点与共享标尺](collinear-alignment.md)中学习竖直列排布、按同源 `anchor` 基因对齐行以及共享坐标轴与物理比例尺。
