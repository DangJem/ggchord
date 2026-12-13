By the end of this page you will have a figure you can open outside R. It has two arcs, one for each sequence, and a band between the parts that match. We will supply the lengths and the matching positions ourselves. You can therefore follow each number from the R code into the figure, even if you have never worked with an alignment file.

<a id="requirements"></a>

## Install this development source {#requirements}

This guide uses the `v0.50.0-beta.2` development code with R 4.1.0 or later and ggplot2 4.0.0 or later. Use the installation command below. A GitHub installation checks the exact commit used to build this manual. If the command installs from `.` instead, start R in the directory containing `DESCRIPTION` in the same checkout as this page.

<!-- ggchord:install -->

```{.r}
stopifnot(file.exists("DESCRIPTION"))
install.packages("remotes")
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
```

Restart R. Different development snapshots can report the same version, `0.49.9002`. Check that the installed package also accepts the two ends of a match as `seq_id` and `seq_id2`. If the check fails, reinstall from the same source as this page before trying the example.

```{.r}
stopifnot(packageVersion("ggchord") == "0.49.9002")
probe <- data.frame(
  seq_id = "A", start = 20, end = 40,
  seq_id2 = "B", start2 = 30, end2 = 50
)
stopifnot(ggchord::validate_ggchord_data(probe, role = "link")$valid)
```

Start with [standard tables](standard-tables.md). For character data, see [sequence grids](grid-guide.md); for multiple tracks, see [scale scope](scale-scope.md).

The first figure only loads `ggchord`. Some later lessons use `library(dplyr)` to select or group rows. If R reports that dplyr is missing on one of those pages, run `install.packages("dplyr")` once, then rerun that example. Each complete example lists the packages it uses at the top.

<a id="first-plot"></a>
<a id="example-first-plot"></a>
<a id="layers"></a>

## Run the first figure {#layers}

Copy the example into a fresh R session. A is 100 bp long and B is 80 bp. The second table gives the four interval boundaries. The final expression displays the plot saved in `comparison`.

Read the code from top to bottom. `library(ggchord)` makes the plotting functions available in this R session. `<-` gives a result a name: `reference` is the table of lengths, and `hit` holds the one match. In `data.frame()`, each named argument becomes a column. The two entries in `c(100, 80)` belong to A and B in that order. In the plotting expression, each `+` adds the following component to the same drawing. Run the whole block, including the last line that prints the figure.

{{example:start-comparison}}

Follow the ribbon from 20–40 bp on A to 30–50 bp on B. Each interval includes 21 bases. The arcs extend beyond the ribbon to the ends of both references.

Try changing only `end` from 40 to 50 and rerun the block. The band now covers 31 bases on A and still covers 21 on B. This is a teaching record you can edit. Reading a real alignment, you would take both endpoints from its file.

<a id="layouts"></a>

## Save your figure {#layouts}

Run this in the same session. The PDF is written to your working directory; `getwd()` prints its location. Change the path and dimensions to suit your manuscript. The [output guide](output.md) shows how to measure labels and margins at that physical size.

```{.r}
library(ggplot2)
ggsave("first-comparison.pdf", plot = comparison, width = 160, height = 110, units = "mm")
```

## Choose what to draw next {#choose}

Follow the [two backbones](chord.md#backbones) to build up a multi-sequence figure, map a single [circular reference](circular.md), inspect an [alignment dot plot](dotplot.md), or combine an overview and a detail with [Fusion](fusion.md). If you already have files, start at [Data and mechanisms](formats.md).

## Flagship figures {#flagships}

Choose a figure by the question you want to answer. Each worked example starts with the biological question, explains the layers, then brings them together in a complete plot.

{{flagships:all}}
