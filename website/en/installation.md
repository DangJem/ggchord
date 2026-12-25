By the end of this page you will have a figure you can open outside R. It has two arcs, one for each sequence, and a band between the parts that match. We will supply the lengths and the matching positions ourselves. You can therefore follow each number from the R code into the figure, even if you have never worked with an alignment file.

<a id="requirements"></a>

## Install this development source {#requirements}

This guide uses the `v0.50.0-beta.2` development code with R 4.1.0 or later and ggplot2 4.0.0 or later. The published guide installs the exact GitHub commit used to build its examples. If you are reading a local preview and the command installs from `.`, start R in the directory containing `DESCRIPTION` in the checkout that built the preview.

<!-- ggchord:install -->

```{.r}
stopifnot(file.exists("DESCRIPTION"))
install.packages("remotes")
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
```

Restart R and run the checks below before trying the example. Several development commits report version `0.49.9002`. For a GitHub installation the first check verifies the installed commit. The last check confirms that the package accepts `seq_id` and `seq_id2` as the two ends of a match. If a check fails, reinstall using the command above.

<!-- ggchord:check-install -->

```{.r}
stopifnot(packageVersion("ggchord") == "0.49.9002")
probe <- data.frame(
  seq_id = "A", start = 20, end = 40,
  seq_id2 = "B", start2 = 30, end2 = 50
)
stopifnot(ggchord::validate_ggchord_data(probe, role = "interval_link")$valid)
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

## Switch between four coordinate systems {#compare-views}

The same two sequences and 21 bp match can be projected onto four multi-sequence coordinate systems by changing only the final `coord_*()` line:

| Coordinate system | Geometry | Best suited for |
| --- | --- | --- |
| `coord_chord()` | Sequences arranged as arcs around one circle | Compact all-by-all genome overview and length proportions |
| `coord_collinear()` | Parallel horizontal rows or vertical columns | Gene order, inversions, local synteny and anchor alignment |
| `coord_spokes()` | Straight rulers radiating from a central hub | One reference hub compared with multiple partner lineages |
| `coord_sankey()` | Mirrored query and subject banks | Directional query → subject flows and span comparisons |

{{example:guide-four-views}}

<a id="layouts"></a>

## Save your figure {#layouts}

Run this in the same session. The PDF is written to your working directory; `getwd()` prints its location. Change the path and dimensions to suit your manuscript. The [output guide](output.md) shows how to measure labels and margins at that physical size.

```{.r}
library(ggplot2)
ggsave("first-comparison.pdf", plot = comparison, width = 160, height = 110, units = "mm")
```

## Choose what to draw next {#choose}

Pick the plot type that matches your biological question — each chapter walks from a minimal example through real-data recipes to a publication flagship: [Chord](chord.md#backbones), [Collinear](collinear.md), [Spokes](radial-synteny.md), [Sankey](sankey.md), [Circular](circular.md), [Dotplot](dotplot.md), [Grid](grid-guide.md), or [Fusion](fusion.md). If you already have FASTA, GFF3, GenBank, BLAST, PAF, or bedGraph files — or want the cross-coordinate guides to `layout_sequences()`, feature lanes, tracks, `scale_for()`, and physical export — visit [Data and operations](formats.md).

## Flagship figures {#flagships}

Choose a figure by the question you want to answer. Each worked example starts with the biological question, explains the layers, then brings them together in a complete plot.

{{flagships:all}}
