Draw two example sequences and connect an interval on A to one on B. The small tables are written in the script, which also gives you a plot to save as a PDF.

<a id="requirements"></a>

## Install the package used by this manual {#requirements}

Use R 4.1.0 or later and ggplot2 4.0.0 or later. [Download the matching source](../../), extract it, then open R in the ggchord directory containing `DESCRIPTION`.

```{.r}
install.packages(c("ggplot2", "remotes"))
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
packageVersion("ggchord")
```

The source for this guide reports version 0.50.0. To install the release distributed by CRAN for use with its own documentation, run the following command in a separate library or R project.

```{.r}
install.packages("ggchord")
```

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
