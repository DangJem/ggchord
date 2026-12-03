Trace a query interval on the left to its subject interval on the right. Each of the four source sequences can appear in both columns, with the same accession and backbone colour.

<a id="map"></a>

## Full figure and R download {#map}

The full-size figure uses 10 × 16 in at 144 dpi. Open the image to read the labels, or run its script with the [matching package](../../) to reproduce the plotted object.

{{example:case-sankey}}

<a id="reading"></a>

## Follow the evidence {#reading}

Choose a ribbon, read its left interval and match its right interval to the target ticks. The width at each end comes from the interval span on that reference. A second copy of the backbone provides another display location for the same sequence.

Read the CDS labels on the outside of each column. The plot assigns individual display instances to these labels, so changing the column gap moves the columns and their labels together. The position of a band across the page carries no count or flow unit.

<a id="small-example"></a>

## Try a smaller example {#small-example}

The [two-column guide](sankey.md) uses two schematic links from A on the left to B on the right. Read their widths before comparing the recorded intervals in the full case.

{{preview:first-sankey}}

<a id="inputs"></a>

## Source records and display choices {#inputs}

The figure uses `flagship_comparison_example$sankey`: seven adjacent-row and three cross-row HSPs retained from the [linear comparison](case-collinear.md), plus 16 CDS. The input tables retain the same endpoint coordinates when the two-column layout is applied.

[Selection script](../../data-raw/generate_flagship_data.R) · [Input files and checksums](../../data-raw/flagship-data-sources.tsv)
