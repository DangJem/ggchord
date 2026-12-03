The short drawing examples use small tables printed in the code. For a complete biological case, the handbook also gives the source of the sequences, annotations, alignments and signals, together with the choices made for the figure.

<a id="sources"></a>

## Trace a figure to its source {#sources}

Start in the [gallery](gallery.md), open a full figure and download its R script. The case identifies the bundled data object and its subset. The [input list and checksums](../../data-raw/flagship-data-sources.tsv) identify the files used for the complete figures, and the [selection script](../../data-raw/generate_flagship_data.R) records the filtering and ordering. For other tutorial inputs, consult the [teaching data sources](../../data-raw/website-data-sources.tsv).

The [artwork and data credits](../ASSET-SOURCES.md) identify the original ggchord illustration and the sources and licences of the website assets. The [package source](../../) includes the code and the installed map recipe used by the examples.

<a id="feedback"></a>

## Report a reproducible problem {#feedback}

Include the smallest input that shows the behaviour, its units, the plot code and the output of `packageVersion("ggchord")`. For placement or clipping, include the output dimensions, device, and a copy of the rendered figure. For an unexpected alignment direction, include the original query and subject endpoints and their strand fields. [Report an issue](https://github.com/DangJem/ggchord/issues)
