完成这一页，你就能得到一幅可以在 R 之外打开的图。图上有两段弧，各代表一条序列；一条带子连接两条序列中相互匹配的部分。我们把序列长度和匹配的位置直接写在代码里。即使你从没读过比对文件，也可以对着图找到每个数字指的是哪里。

<a id="requirements"></a>

## 安装这份开发源码 {#requirements}

本教程使用 `v0.50.0-beta.2` 开发版，需要 R 4.1.0 或更高版本、ggplot2 4.0.0 或更高版本。官网安装命令会安装构建本页示例所用的 GitHub 提交。如果你正在阅读本地预览，且命令从 `.` 安装，请在生成这份预览的 checkout 中，从含 `DESCRIPTION` 的目录启动 R。

<!-- ggchord:install -->

```{.r}
stopifnot(file.exists("DESCRIPTION"))
install.packages("remotes")
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
```

重启 R，先运行下面的检查，再尝试示例。多个开发提交可能使用相同的版本号 `0.49.9002`。从 GitHub 安装时，第一项会核对已安装包的提交。最后一项检查已安装的包能否识别匹配两端的 `seq_id` 和 `seq_id2`。如果检查失败，请用上方命令重新安装。

<!-- ggchord:check-install -->

```{.r}
stopifnot(packageVersion("ggchord") == "0.49.9002")
probe <- data.frame(
  seq_id = "A", start = 20, end = 40,
  seq_id2 = "B", start2 = 30, end2 = 50
)
stopifnot(ggchord::validate_ggchord_data(probe, role = "interval_link")$valid)
```

先了解[标准科学数据表](standard-tables.md)。字符数据见[普通序列网格与多序列比对](grid-guide.md)，多轨道配置见[标度作用域](scale-scope.md)。

第一张图只需载入 `ggchord`。后面的部分课程会用 `library(dplyr)` 挑选或分组记录。如果读到这些课程时 R 提示没有 dplyr，先运行一次 `install.packages("dplyr")`，再运行该示例。每个完整示例都会在开头载入它用到的包。

<a id="first-plot"></a>
<a id="example-first-plot"></a>
<a id="layers"></a>

## 运行第一张图 {#layers}

将示例复制到新的 R 会话。A 长 100 bp，B 长 80 bp。第二张表给出两段区间的四个边界。最后一行显示保存在 `comparison` 中的图。

可以从上到下读这段代码。`library(ggchord)` 让这次 R 会话可以使用绘图函数。`<-` 给结果取名字，这里的 `reference` 是全长表，`hit` 保存一条匹配。在 `data.frame()` 里，每个具名参数构成一列。`c(100, 80)` 中的两个数依次属于 A 和 B。绘图语句中的每个 `+` 都把后面一项加到同一张图上。运行整个代码块，包括末尾显示成图的那一行。

{{example:start-comparison}}

沿连带从 A 的 20–40 bp 找到 B 的 30–50 bp。两端各含 21 个碱基，弧线则延伸到各自参考序列的末端。

可以只把 `end` 从 40 改为 50，再运行整个代码块。连带在 A 上现在覆盖 31 个碱基，在 B 上仍覆盖 21 个。这是可以动手修改的教学记录；阅读真实比对时，两端的坐标都应从文件中取得。

## 切换四种多序列坐标系 {#compare-views}

只需替换最后一行 `coord_*()`，完全相同的两条序列和这条 21 bp 匹配就能投影到四种多序列坐标系中：

| 坐标系 | 几何排布 | 最适合回答的科学问题 |
| --- | --- | --- |
| `coord_chord()` | 多条序列沿同一圆周排成圆弧 | 全基因组两两共线性总览与全长占比比较 |
| `coord_collinear()` | 平行的水平行或竖直列 | 基因顺序、倒位、局部共线性与同源锚点对齐 |
| `coord_spokes()` | 从中心枢纽向外放射的直线标尺 | 单核心基因组与多个伙伴谱系在宽阔扇区中的对比 |
| `coord_sankey()` | 镜像排布的查询列与目标列 | 有向查询 → 目标流向与清晰的区间宽窄对比 |

{{example:guide-four-views}}

<a id="layouts"></a>

## 保存这张图 {#layouts}

在同一会话运行下列代码，PDF 将写入当前工作目录，可以运行 `getwd()` 查看目录在哪。可按稿件要求修改路径和尺寸。[输出指南](output.md)说明怎样在实际尺寸下测量标签和边距。

```{.r}
library(ggplot2)
ggsave("first-comparison.pdf", plot = comparison, width = 160, height = 110, units = "mm")
```

## 选择下一种图形 {#choose}

按你的生物学问题直接进入对应的图形章节——每章都从最简示例出发，经真实数据进阶案例直至发表级旗舰图：[弦图](chord.md#backbones)、[共线性图](collinear.md)、[辐条图](radial-synteny.md)、[桑基双列图](sankey.md)、[环形与多环图](circular.md)、[序列点阵图](dotplot.md)、[序列网格图](grid-guide.md)或[Fusion 多视图组合](fusion.md)。如果手头已有 FASTA、GFF3、GenBank、BLAST、PAF 或 bedGraph 文件，或者想系统查阅 `layout_sequences()`、特征分道、定量轨带、`scale_for()` 与物理尺寸导出等跨坐标系机制，请前往[数据与操作](formats.md)。

## 旗舰图 {#flagships}

先想一想自己要回答什么问题，再选一幅图。每篇案例从一个具体问题出发，拆开讲解各个图层，最后给出完整代码和成图。

{{flagships:all}}
