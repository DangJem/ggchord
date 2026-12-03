画出两条示意序列，将 A 上的一段区间连接到 B。输入表直接写在代码里，生成的图可以保存为 PDF。

<a id="requirements"></a>

## 安装本手册配套的软件包 {#requirements}

请使用 R 4.1.0 或更高版本、ggplot2 4.0.0 或更高版本。[下载本手册配套的源码](../../)，解压后在含 `DESCRIPTION` 的 ggchord 目录中打开 R。

```{.r}
install.packages(c("ggplot2", "remotes"))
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
