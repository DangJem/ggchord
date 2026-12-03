Which aligned intervals follow the same order on parallel rows? Read the four references against their own bp axes, then trace the ribbons between them.

<a id="map"></a>

## Full figure and R download {#map}

The full-size figure uses 12 × 8 in at 144 dpi. Open the image to read the labels, or run its script with the [matching package](../../) to reproduce the plotted object.

{{example:case-collinear}}

<a id="reading"></a>

## Follow the evidence {#reading}

Start with a solid-outlined ribbon joining neighbouring rows. Follow both edges to see the length of the observed interval on each reference. Then find a dashed outline crossing an intervening row. The detour gives that longer-range link a visible route; its endpoints still identify the same source intervals.

Use the 10,000 bp scale bar to compare distances along a row. The CDS arrows supply strand and gene order; ribbons use a separate percent-identity legend. Nearby labels follow their own CDS, including where one moves aside to make room.

<a id="small-example"></a>

## Try a smaller example {#small-example}

Use the [two-row example](collinear.md) to compare wide and narrow intervals on illustrative references A and B. Then follow an interval across nonadjacent rows in the complete figure.

{{preview:first-collinear}}

<a id="inputs"></a>

## Source records and display choices {#inputs}

The script uses `flagship_comparison_example$collinear`. Seven HSPs connect adjacent rows and three span non-adjacent rows. The four reference lengths and 16 selected CDS are shared with the [two-column case](case-sankey.md); row order controls which connections cross a row.

[Selection script](../../data-raw/generate_flagship_data.R) · [Input files and checksums](../../data-raw/flagship-data-sources.tsv)
