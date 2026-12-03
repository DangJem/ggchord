Four full-length references form a 4 × 4 matrix of ordered query–subject pairs. The plot draws one segment per original HSP, retaining all 32 provided records.

<a id="map"></a>

## Full figure and R download {#map}

The full-size figure uses 13 × 12 in at 144 dpi. Open the image to read the labels, or run its script with the [matching package](../../) to reproduce the plotted object.

{{example:case-dotplot}}

<a id="reading"></a>

## Follow the evidence {#reading}

Find the MT108731.1 column and the MT118296.1 row: the cell contains seven HSPs. The mirror cell has zero input records. The supplied comparisons cover six unordered pairs once, without reciprocal copies or self-comparisons. Empty cells therefore describe the supplied evidence.

Colour encodes the recorded percent identity and line width encodes alignment length. The segment slope follows biological direction and the display directions of the two axes. The gap separating accessions on an axis has no source bases.

<a id="small-example"></a>

## Try a smaller example {#small-example}

The [one-segment dot plot](dotplot.md) uses illustrative references A and B. Locate its four endpoint coordinates before following a recorded HSP in the complete matrix.

{{preview:first-dotplot}}

<a id="inputs"></a>

## Source records and display choices {#inputs}

The script uses `flagship_dotplot_example$links` and `flagship_dotplot_example$cell_labels`. The latter records the counts and label positions for a 4,000 bp gap. Recompute the label positions if you change axis order or spacing. Summary envelopes used for ribbons lack the per-HSP endpoint evidence required by this plot.

[Selection script](../../data-raw/generate_flagship_data.R) · [Input files and checksums](../../data-raw/flagship-data-sources.tsv)
