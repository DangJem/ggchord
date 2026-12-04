By the end of this page you will have a figure you can open outside R. It has two arcs, one for each sequence, and a band between the parts that match. We will supply the lengths and the matching positions ourselves. You can therefore follow each number from the R code into the figure, even if you have never worked with an alignment file.

<a id="requirements"></a>

## Use the development version {#requirements}

Start a fresh R session. This manual uses ggchord 0.50.0 with R 4.1.0 or later and ggplot2 4.0.0 or later. If ggchord is already installed, check which version R will load.

```{.r}
packageVersion("ggchord")
```

If 0.50.0 is already installed, continue to the first figure. Otherwise install the development branch with the commands below. In a new R session check that the reported ggchord version is 0.50.0.

```{.r}
install.packages("remotes")
remotes::install_github("DangJem/ggchord", ref = "v0.50.0", dependencies = NA, upgrade = "never")
```

If you already have a local checkout of the 0.50.0 branch, run `remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)` from its package directory.

<a id="first-plot"></a>
<a id="example-first-plot"></a>
<a id="layers"></a>

## Run the first figure {#layers}

Copy the example into a fresh R session. A is 100 bp long and B is 80 bp. The second table gives the four interval boundaries. The final expression displays the plot saved in `comparison`.

{{example:start-comparison}}

Follow the ribbon from 20–40 bp on A to 30–50 bp on B. Each interval includes 21 bases. The arcs extend beyond the ribbon to the ends of both references.

<a id="layouts"></a>

## Save your figure {#layouts}

Run this in the same session. The PDF is written to your working directory. Change the path and dimensions to suit your manuscript. The [output guide](output.md) shows how to measure labels and margins at that physical size.

```{.r}
ggplot2::ggsave("first-comparison.pdf", plot = comparison, width = 160, height = 110, units = "mm")
```

## Choose what to draw next {#choose}

Follow the [two backbones](chord.md#backbones) to build up a multi-sequence figure, map a single [circular reference](circular.md), inspect an [alignment dot plot](dotplot.md), or combine an overview and a detail with [Fusion](fusion.md). If you already have files, start at [Data and mechanisms](formats.md).
