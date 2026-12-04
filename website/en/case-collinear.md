Which aligned intervals follow the same order on parallel rows? Read the four references against their own bp axes, then trace the ribbons between them.

## Choose the row order and observations {#inputs}

The script uses `flagship_comparison_example$collinear`. Seven HSPs connect adjacent rows and three span non-adjacent rows. The four reference lengths and 16 selected CDS are shared with the [two-column case](case-sankey.md); row order controls which connections cross a row.

Each accession occupies one row at its full reference length. Each of the 16 selected CDS supplies both its arrow and its name. Alternating the label side within an accession gives nearby names room while retaining their links to the original arrows.

{{snippet:case-collinear:inputs}}

The first ribbon layer takes the adjacent-row table. The next object adds the individually routed cross-row ribbons. The backbone arrows go on top so their directions remain visible at the ribbon ends.

{{snippet:case-collinear:drawing}}

<a id="small-example"></a>

## Route a band past an intervening row {#layers}

The script draws adjacent links together. For each remaining link it looks up both row indices. The distance between them and the starting row set the outward bend. The dashed outline makes this class of routes easy to find. Changing the bend leaves the four stored endpoint coordinates in place.

{{snippet:case-collinear:routes}}

<a id="reading"></a>

In the finished plot, compare a solid ribbon between neighbours with a dashed ribbon crossing a middle row. Both widths can be read against the row coordinates. The 10,000 bp scale bar helps compare distances along a single row.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord 0.50.0. The figure shown below uses a 12 × 8 in canvas at 144 dpi.

{{example:case-collinear}}
