点阵图把查询序列放在横轴、目标序列放在纵轴。平面上的每个点 `(x, y)` 代表一对坐标；一条局部比对（HSP）连接它的起点对与终点对，形成斜线段，其斜率正负直接揭示相对链向。

## 从四个坐标读懂一条比对线段 {#draw}

这条单行 HSP 将 A（`20–40 bp`）连至 B（`30–50 bp`）。在双链同为正向且双轴递增时，线段从 `(20, 30)` 笔直上升到 `(40, 50)`。

{{example:first-dotplot}}

起止坐标始终按升序保存（`start <= end`、`start2 <= end2`），端点如何配对由 `strand` 与 `strand2` 决定。在规范字段旁保留原始比对列，便于随时回溯核对每条斜线。

## 叠加多条不同方向的线段 {#adapt}

再加入两条匹配：一条 6 bp 正向短匹配（`A 70–75` 对 `B 10–15`）向右上方延伸；一条反向匹配（`A 45–56` 对 `B 60–71`，`strand2 = "-"`）则从 `(45, 71)` 向右下方滑落至 `(56, 60)`。

{{example:dotplot-pair}}

即使在负链上也保持 `start2 <= end2`，就能把真正的生物学倒位与显示轴翻转清楚区分开——详见[双轴方向与斜率](dotplot-axes.md)。

## 对照共线性连带与点阵图结构特征 {#patterns}

下面五列用 20 碱基人工区块对比查询序列 Q 与目标序列 S：上方为共线性连带，下方为同一组区间在 `coord_dotplot()` 中的投影。顺着铁锈色区块 **B** 追踪五种典型结构变异：

{{example:dotplot-block-patterns}}

| 结构模式 | `coord_dotplot()` 中的几何特征 |
| --- | --- |
| 基线共线 | A、B、C、D 沿同一条连续上升对角线排列。 |
| 倒位 | B 在 S 上反向；连带发生扭转，点阵线段从 `(21, 40)` 下降至 `(40, 21)`。 |
| 插入 / 缺失 | S 中插入的区块 X 将 C 与 D 整体上推 20 位，对角线出现纵向错位。 |
| 易位 | B 移至 S 上 D 的后方，仍保持上升斜率，但纵坐标平移到 `61–80`。 |
| 重复 | Q 上的单个 B 对应 S 上两个拷贝，在 `21–40` 上方形成两条平行线段。 |

## 绘制精确 k-mer 词匹配云 {#words}

在运行带缺口比对之前，用 `find_kmer_matches()` 扫描精确 k-mer 并由 `geom_dotplot_point()` 绘图，可以迅速暴露连续对角线、串联重复与局部分化。下例检索两条随包仙人掌叶绿体序列（`AF191659.1` 与 `AF191658.1`，去缺口自 [Biopython 教学比对](https://github.com/biopython/biopython/blob/master/Doc/examples/opuntia.aln)）间的正向 5-mer，呈现与经典点阵工具 [Dotter](https://pubmed.ncbi.nlm.nih.gov/8566757/) 相似的主对角线与背景词点云。

{{example:dotplot-word-matches}}

下一节：在[双轴方向与斜率](dotplot-axes.md)中区分生物倒位与展示轴翻转，并理清 `x_gap` 与 `x_group_gap` 的单位差异。

## 旗舰图 {#flagships}

查看四序列全对全比对矩阵旗舰图，了解分箱 k-mer 背景云与 BLASTN HSP 线段的叠合效果。读取 BLAST/PAF 文件与筛选记录请见[读取比对与关系](import-relations.md)及[证据运算](evidence-operations.md)。

{{flagships:dotplot}}
