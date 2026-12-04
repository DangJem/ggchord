Read the 2,686 bp pUC19 circle from the backbone outwards. Nine feature intervals and the restriction annotations share this complete circular reference.

## Choose a complete circular reference {#inputs}

The selected entry contains nine feature intervals and 39 cut observations at 33 distinct labelled boundaries. The same recipe draws the other twelve maps in the [plasmid catalogue](plasmid-catalog.md).

The pUC19 entry keeps the complete molecule, its feature intervals, cut observations and independent primer records in separate tables. The recipe registers the complete reference before placing the intervals. The feature layer uses the recorded category and strand to draw bodies; the label layer anchors names to the feature layer by ID.

{{snippet:case-circular:inputs}}

In the map recipe this layer uses the feature shape and colour recorded for each interval. The named layer keeps the placed geometry available when the labels are added later.

{{snippet:plasmid-recipe:feature-layer}}

<a id="small-example"></a>

## Group labels at coincident boundaries {#layers}

For a callout, the recipe chooses the top-strand cut when available and otherwise the bottom-strand cut. It groups names by reference and boundary, storing the contributing site IDs. The cut layer still draws the original observations. A merged text label thus reports several observations at one place.

{{snippet:plasmid-recipe:site-labels}}

<a id="reading"></a>

On the map, the reverse-strand lacZα arrow spans 146–469 bp. Its label stays bound to that arrow even where nearby features occupy separate lanes. In the outer ring, each cut label points back to one boundary, so several enzyme names can share a leader.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord 0.50.0. The figure shown below uses a 10 × 8 in canvas at 110 dpi. The full map recipe is included so you can follow the drawing from the backbone to the outer callouts.

{{example:case-circular}}
