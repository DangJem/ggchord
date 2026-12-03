Draw two complete phage genomes and join one pair of aligned intervals. You will use the package data and save a PDF that you can open outside R.

<a id="requirements"></a>

## Install the package used by this manual {#requirements}

Use R 4.1.0 or later and ggplot2 4.0.0 or later. [Download the matching source](../../), extract it, and open R in the extracted ggchord directory containing `DESCRIPTION`. The examples use dplyr for data selection.

```{.r}
install.packages(c("ggplot2", "dplyr", "remotes"))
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

Copy the whole example into a fresh R session. The reference table supplies the two complete lengths, 64,323 and 32,090 bp. The alignment table supplies one row with two endpoints on each genome. The final expression displays the plot stored as `comparison`.

{{example:start-comparison}}

Follow the edge of the band to MT108731.1. It meets the backbone from 26,298 to 51,139 bp. On MT118296.1 the same alignment spans 7,121–31,959 bp. Both arcs extend beyond the band because they show the complete references.

<a id="layouts"></a>

## Save your figure {#layouts}

Run this in the same session. The PDF is written to your working directory. Change the path and dimensions to suit your manuscript. The [output guide](output.md) shows how to measure labels and margins at that physical size.

```{.r}
ggplot2::ggsave("first-comparison.pdf", plot = comparison, width = 160, height = 110, units = "mm")
```

## Choose what to draw next {#choose}

Follow the [two backbones](chord.md#backbones) to build up a multi-sequence figure, map a single [circular reference](circular.md), inspect an [alignment dot plot](dotplot.md), or combine an overview and a detail with [Fusion](fusion.md). If you already have files, start at [Data and mechanisms](formats.md).
