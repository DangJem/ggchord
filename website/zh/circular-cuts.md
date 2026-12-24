标记在 `396 bp` 的符号可能代表从第 `396` 个碱基开始的识别序列，也可能代表落在第 `396` 与 `397` 碱基*之间*的链切口。`ggchord` 清晰区分序列检索、引物结合区间、单碱基位点与碱基间酶切边界——无论在完整质粒圆环还是单碱基放大视图下都丝毫不混。

## 在环形质粒上直接检索并绘制引物与酶切位点 {#ring-scan}

从 `ggchord` 随包附带的真实 FASTA 文件（`pUC19.fna`）起步。开启 `keep_sequence = TRUE` 保留 DNA 序列字符串后，**`find_restriction_sites()`** 与 **`find_primer_bindings(..., primers = primer_catalog())`** 即可直接在闭环上（`circular = TRUE`）检索真实酶切边界和测序引物。由于两者均返回规范类型表，`geom_primer(data = primers)` 与 `geom_cuts(data = cuts)` 无需重复书写坐标映射。

{{example:circular-primers-cuts-ring}}

## 在局部放大窗口中核对引物结合区间 {#binding}

接着放大检视 pUC19 的 `370–490 bp` 多克隆区。存储注释将 `M13 fwd` 定位在 `379–395 bp`（`+` 链）、`M13 rev` 定位在 `465–481 bp`（`-` 链），箭头方向即对应各自的 `5' -> 3'` 延伸方向。

{{example:circular-primer-sites}}

## 在单碱基分辨率下解读交错酶切边界 {#boundaries}

继续放大到 `394–403` 碱基。阴影识别区覆盖 `396–401 bp`，中点 `pos` 标记首个识别碱基；顶链切口紧跟第 `396` 个碱基之后（`cut_top = 396`），底链切口紧跟第 `400` 个碱基之后（`cut_bottom = 400`）。碱基间边界按其前方碱基数计数（`0..L`，其中 `0` 位于碱基 `1` 之前）；缺失值 `NA` 表示切口位置未知。

{{example:circular-cut-detail}}

单碱基位点使用 `geom_site()`，已知酶切边界（`boundary` 与 `boundary2`）使用 `geom_cuts()`。此处 `shape = "tick"` 分别标出顶链与底链的切口位置。

> **数据与操作延伸阅读：** [序列检索、翻译与统计](sequence-biology.md)以及[坐标、单位与标识](coordinates-identity.md)。

下一节：在[阅读密集质粒图谱](circular-density.md)中学习高密度标签收集、内外部回退排布与诊断工具。
