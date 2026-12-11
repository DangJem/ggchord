Read the 2,686 bp pUC19 circle from the backbone outwards. Nine feature intervals and the restriction annotations share this complete circular reference. To practise finding the origin and reading both strands, follow the [two-gene circular map](circular.md#adapt) before tracing the nine features here.

## Choose a complete circular reference {#inputs}

The selected entry contains nine feature intervals and 39 cut observations at 33 distinct labelled boundaries. Choose one arrow and follow its outline along the circle. Its tip shows direction, and its two ends mark the stretch of sequence covered by this annotation. The [plasmid map index](plasmid-catalog.md) leads to twelve other references for comparison.

The pUC19 entry keeps the complete molecule, its feature intervals, cut observations and independent primer records in separate tables. The recipe registers the complete reference before placing the intervals. The feature layer uses the recorded shapes, colours and strands to draw the intervals. For pUC19, the span from start to end gives the feature length. The extra one counts both end bases. That length sets the order in which overlapping features are placed. Names can then refer back to the placed features by layer ID.

{{snippet:case-circular:inputs}}

In the map recipe this layer uses the feature shape and colour recorded for each interval. The named layer keeps the placed geometry available when the labels are added later.

{{snippet:plasmid-features:feature-layer}}

<a id="small-example"></a>

## Group labels at coincident boundaries {#layers}

For a callout, the recipe chooses the top-strand cut when available and otherwise the bottom-strand cut. It groups names by reference and boundary, storing the contributing site IDs. The label layer reads those boundaries directly. If several observations share a boundary, their names share one leader.

{{snippet:plasmid-cuts:site-labels}}

Compare the number of cut observations with the number of distinct labelled boundaries. Find a combined enzyme label outside pUC19 and follow it to the single position it identifies.

{{step:case-circular:check}}

<a id="reading"></a>

On the map, the reverse-strand lacZα arrow spans 146–469 bp. Its label stays bound to that arrow even where nearby features occupy separate lanes. In the outer ring, each cut label points back to one boundary, so several enzyme names can share a leader.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord v0.50.0-beta.2. The figure shown below uses a 10 × 8 in canvas at 110 dpi. Copy the block starting with the three library calls. The final `view_ggchord()` call gives the labels this space even when the current plot pane is small.

{{example:case-circular}}
