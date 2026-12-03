How do four genomes share aligned regions? Follow a single ribbon from its query interval to its subject interval, then look along each backbone for neighbouring coding sequences.

<a id="map"></a>

## Full figure and R download {#map}

The full-size figure uses 12 × 10 in at 144 dpi. Open the image to read the labels, or run its script with the [matching package](../../) to reproduce the plotted object.

{{example:case-chord}}

<a id="reading"></a>

## Follow the evidence {#reading}

Find MT108731.1 and MT118296.1 by their backbone colours. One recorded HSP joins 26,298–51,139 bp on the first to 7,121–31,959 bp on the second. The band ends span these intervals. Its fill gives percent identity. The separate Strand legend describes the arrow on each CDS.

Compare the arrow of one CDS with the numbered ticks on its own backbone. Two references are reversed for display. Their original coordinates and biological strands can still be read from the input. Curvature and routing change the path between the endpoints.

<a id="small-example"></a>

## Try a smaller example {#small-example}

Trace a schematic interval pair between A and B in the [one-ribbon example](multi-sequence-links.md). Use the same reading technique to follow a recorded HSP in the full figure above.

{{preview:first-chord}}

<a id="inputs"></a>

## Source records and display choices {#inputs}

The public script reads `flagship_comparison_example$chord`. It draws four complete reference lengths, 12 HSPs and 20 CDS. The source selection kept HSPs at least 900 bp long with identity of at least 75%, then selected up to three of the longest for each pair. Each selected CDS retains its source strand.

[Selection script](../../data-raw/generate_flagship_data.R) · [Input files and checksums](../../data-raw/flagship-data-sources.tsv)
