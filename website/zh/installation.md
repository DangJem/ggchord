用随包数据画出两条完整噬菌体基因组，以一条连带连接两个比对区间，再保存一份可在 R 之外打开的 PDF。

<a id="requirements"></a>

## 安装本手册配套的软件包 {#requirements}

使用 R 4.1.0 或更高版本，以及 ggplot2 4.0.0 或更高版本。[下载配套源码](../../)，解压后在含有 `DESCRIPTION` 的 ggchord 目录中打开 R。示例使用 dplyr 选择数据。

```{.r}
install.packages(c("ggplot2", "dplyr", "remotes"))
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
packageVersion("ggchord")
```

本手册配套源码的版本为 0.50.0。若要使用 CRAN 发布版及其配套文档，可在独立的包库或 R 项目中运行下列命令。

```{.r}
install.packages("ggchord")
```

<a id="first-plot"></a>
<a id="example-first-plot"></a>
<a id="layers"></a>

## 运行第一张图 {#layers}

把完整示例复制到新的 R 会话。参考表给出两条基因组全长，分别为 64,323 和 32,090 bp。比对表提供一行记录，其中每条基因组各有两个端点。最后一行显示保存在 `comparison` 中的图。

{{example:start-comparison}}

沿带边看到 MT108731.1 一侧，带与骨架相交的范围是 26,298 至 51,139 bp。在 MT118296.1 上，同一条比对覆盖 7,121 至 31,959 bp。两个弧都越过带边继续延伸，因为骨架表示完整参考序列。

<a id="layouts"></a>

## 保存这张图 {#layouts}

在同一会话运行下列代码，PDF 将写入当前工作目录。可按稿件要求修改路径和尺寸。[输出指南](output.md)说明怎样在实际尺寸下测量标签和边距。

```{.r}
ggplot2::ggsave("first-comparison.pdf", plot = comparison, width = 160, height = 110, units = "mm")
```

## 选择下一种图形 {#choose}

从[两条骨架](chord.md#backbones)逐步搭建多序列图，绘制[单序列圆图](circular.md)，在[比对点图](dotplot.md)上检查匹配，或用 [Fusion](fusion.md)连接总览图和详图。手头已有文件时，可以从[数据与机制](formats.md)开始。
