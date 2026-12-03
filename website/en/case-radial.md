Choose one of the four spokes and trace its alignments to the other references. The spoke view and the [chord case](case-chord.md) use the same 12 HSPs and 20 CDS.

<a id="map"></a>

## Full figure and R download {#map}

The full-size figure uses 12 × 10.5 in at 144 dpi. Open the image to read the labels, or run its script with the [matching package](../../) to reproduce the plotted object.

{{example:case-radial}}

<a id="reading"></a>

## Follow the evidence {#reading}

Read from the sequence name towards the inner end of a spoke. Use that spoke’s ticks to find a CDS or a ribbon endpoint. The solid outline joins neighbouring spokes. A dashed outline joins non-neighbours and bends outward past an intervening spoke.

Match the MT108731.1–MT118296.1 band to the chord view. The stored directions differ between the displays. At both ends the original reference ID and bp interval remain available, so the geometry can be compared with the alignment record.

<a id="small-example"></a>

## Try a smaller example {#small-example}

Use the [spoke example](radial-synteny.md) to follow two schematic pairs from A to B and C. Then match the named genomes in the full figure to its Reference legend.

{{preview:first-radial}}

<a id="inputs"></a>

## Source records and display choices {#inputs}

The script reads `flagship_comparison_example$radial`. Source order supplies the spoke neighbours. The plot starts at 45 degrees and leaves an inner opening; line type is mapped from the distance between spoke indices. Identity is read from ribbon fill.

[Selection script](../../data-raw/generate_flagship_data.R) · [Input files and checksums](../../data-raw/flagship-data-sources.tsv)
