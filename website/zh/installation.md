完成这一页，你就能得到一幅可以在 R 之外打开的图。图上有两段弧，各代表一条序列；一条带子连接两条序列中相互匹配的部分。我们把序列长度和匹配的位置直接写在代码里。即使你从没读过比对文件，也可以对着图找到每个数字指的是哪里。

<a id="requirements"></a>

## 使用开发版 {#requirements}

打开新的 R 会话。本手册使用 ggchord 0.50.0，要求 R 4.1.0 或更高版本、ggplot2 4.0.0 或更高版本。若已安装 ggchord，先查清当前 R 会载入的版本。

```{.r}
packageVersion("ggchord")
```

若已安装 0.50.0，可直接绘制第一张图。否则，用下列命令从开发分支安装。新开 R 会话，确认查询得到的 ggchord 版本为 0.50.0。

```{.r}
install.packages("remotes")
remotes::install_github("DangJem/ggchord", ref = "v0.50.0", dependencies = NA, upgrade = "never")
```

若本机已有 0.50.0 分支，也可在其包目录内运行 `remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)`。

<a id="first-plot"></a>
<a id="example-first-plot"></a>
<a id="layers"></a>

## 运行第一张图 {#layers}

将示例复制到新的 R 会话。A 长 100 bp，B 长 80 bp。第二张表给出两段区间的四个边界。最后一行显示保存在 `comparison` 中的图。

{{example:start-comparison}}

沿连带从 A 的 20–40 bp 找到 B 的 30–50 bp。两端各含 21 个碱基，弧线则延伸到各自参考序列的末端。

<a id="layouts"></a>

## 保存这张图 {#layouts}

在同一会话运行下列代码，PDF 将写入当前工作目录。可按稿件要求修改路径和尺寸。[输出指南](output.md)说明怎样在实际尺寸下测量标签和边距。

```{.r}
ggplot2::ggsave("first-comparison.pdf", plot = comparison, width = 160, height = 110, units = "mm")
```

## 选择下一种图形 {#choose}

从[两条骨架](chord.md#backbones)逐步搭建多序列图，绘制[单序列圆图](circular.md)，在[比对点图](dotplot.md)上检查匹配，或用 [Fusion](fusion.md)连接总览图和详图。手头已有文件时，可以从[数据与机制](formats.md)开始。
