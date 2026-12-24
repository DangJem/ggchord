What happens to a four-genome comparison if each reference gets a straight ruler pointing out from the centre as a spoke? Choose one spoke, follow a ribbon to a second one, and read the two intervals against their own ticks. The inputs are the same 12 HSPs and 20 coding sequences as in the [chord case](case-chord.md). Reusing them lets you concentrate on two new questions: which spokes are neighbours, and how should a band travel between them? The [three-spoke lesson](radial-synteny.md#draw) shows where each ribbon meets the ruler on its spoke. Here that same reading step applies to each genome pair.

## Take the same records from another view {#inputs}

The script reads `flagship_comparison_example$radial` and projects it with `coord_spokes()`. Source order supplies the spoke neighbours. The plot starts at 45 degrees and leaves an inner opening; line type is mapped from the distance between spoke indices. Identity is read from ribbon fill.

The reference table fixes the order around the centre. The same accessions, CDS identifiers and matches are available in the chord case, which makes a change of geometry easy to check against a particular source record.

{{snippet:case-radial:inputs}}

Compare the two mappings in the ribbon layer. The body colour comes from identity, while the border line type comes from position in the spoke order. The backbone colour identifies the accession.

{{snippet:case-radial:drawing}}

The gene labels use explicit per-CDS `label_fixed()` offsets tuned specifically for this 12 × 10.5 in publication canvas so callouts sit cleanly in the open wedges between ribbon routes. For routine exploratory plots, a single `geom_gene_label(aes(label = label), layer = "genes", label_layout = label_repel())` call handles label placement automatically without hand-tuned coordinates. The border line type describes spoke adjacency; it does not indicate whether a ribbon avoided a feature.

<a id="small-example"></a>

## Classify neighbours around the circle {#layers}

There are four spokes. A distance of one index joins neighbours. A distance of three also joins neighbours because the fourth spoke meets the first around the circle. The other distance, two, crosses an intervening spoke. The ribbon layer maps this class to line type, and maps identity to fill independently.

{{snippet:case-radial:routes}}

Count how many observations use each route. A neighbour can sit on either side of a spoke, including across the boundary between the first and last spoke. The remaining pairs cross the interior.

{{step:case-radial:routes-count}}

<a id="reading"></a>

Read the ribbon between MT108731.1 and MT118296.1 against the ticks on each spoke. The chord case shows the same two intervals on arcs, allowing a direct comparison of the two layouts.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord v0.50.0-beta.2. The figure shown below uses a 12 × 10.5 in canvas at 144 dpi.

{{example:case-radial}}
