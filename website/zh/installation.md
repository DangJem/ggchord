完成这一页，你就能得到一幅可以在 R 之外打开的图。图上有两段弧，各代表一条序列；一条带子连接两条序列中相互匹配的部分。我们把序列长度和匹配的位置直接写在代码里。即使你从没读过比对文件，也可以对着图找到每个数字指的是哪里。

<a id="requirements"></a>

## 安装测试版 {#requirements}

打开新的 R 会话。本手册使用 ggchord v0.50.0-beta.1，要求 R 4.1.0 或更高版本、ggplot2 4.0.0 或更高版本。若已安装 ggchord，先查清当前 R 会载入的版本。

```{.r}
packageVersion("ggchord")
```

如果 R 显示 0.49.9001，可直接绘制第一张图。否则按下列 GitHub 标签安装，然后在新会话中再次查询。R 包版本采用数字字段，因此此测试版报告为 0.49.9001。

```{.r}
install.packages("remotes")
remotes::install_github("DangJem/ggchord", ref = "v0.50.0-beta.1", dependencies = NA, upgrade = "never")
```

若本机已有此测试版的本地检出，也可在其包目录内运行 `remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)`。

第一张图只需载入 `ggchord`。后面的部分课程会用 `library(dplyr)` 挑选或分组记录。如果读到这些课程时 R 提示没有 dplyr，先运行一次 `install.packages("dplyr")`，再运行该示例。每个完整示例都会在开头载入它用到的包。

<a id="first-plot"></a>
<a id="example-first-plot"></a>
<a id="layers"></a>

## 运行第一张图 {#layers}

将示例复制到新的 R 会话。A 长 100 bp，B 长 80 bp。第二张表给出两段区间的四个边界。最后一行显示保存在 `comparison` 中的图。

可以从上到下读这段代码。`library(ggchord)` 让这次 R 会话可以使用绘图函数。`<-` 给结果取名字，这里的 `reference` 是全长表，`hit` 保存一条匹配。在 `data.frame()` 里，每个具名参数构成一列。`c(100, 80)` 中的两个数依次属于 A 和 B。绘图语句中的每个 `+` 都把后面一项加到同一张图上。运行整个代码块，包括末尾显示成图的那一行。

{{example:start-comparison}}

沿连带从 A 的 20–40 bp 找到 B 的 30–50 bp。两端各含 21 个碱基，弧线则延伸到各自参考序列的末端。

可以只把 `qend` 从 40 改为 50，再运行整个代码块。连带在 A 上现在覆盖 31 个碱基，在 B 上仍覆盖 21 个。这是可以动手修改的教学记录；阅读真实比对时，两端的坐标都应从文件中取得。

<a id="layouts"></a>

## 保存这张图 {#layouts}

在同一会话运行下列代码，PDF 将写入当前工作目录，可以运行 `getwd()` 查看目录在哪。可按稿件要求修改路径和尺寸。[输出指南](output.md)说明怎样在实际尺寸下测量标签和边距。

```{.r}
library(ggplot2)
ggsave("first-comparison.pdf", plot = comparison, width = 160, height = 110, units = "mm")
```

## 选择下一种图形 {#choose}

从[两条骨架](chord.md#backbones)逐步搭建多序列图，绘制[单序列圆图](circular.md)，在[比对点图](dotplot.md)上检查匹配，或用 [Fusion](fusion.md)连接总览图和详图。手头已有文件时，可以从[数据与机制](formats.md)开始。

## 旗舰图 {#flagships}

先想一想自己要回答什么问题，再选一幅图。每篇案例从一个具体问题出发，拆开讲解各个图层，最后给出完整代码和成图。

{{flagships:all}}
