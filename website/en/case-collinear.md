Do two sets of matching regions occur in the same order along their genomes? With four sequences drawn as rows, you can follow the ticks on one row, then compare the order of the corresponding intervals on another. Some pairs sit on neighbouring rows. Others have a row in between, so the figure gives their bands a distinct route and outline. Both kinds still land on the coordinates in their alignment records. If two bands cross and you lose track of them, [read two matches on parallel rows](collinear.md#draw) before returning to the four genomes.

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

Count the two kinds of routes before adding layers. Adjacent-row observations draw between neighbours. Each entry in the second count gets its own path across one or more intervening rows.

{{step:case-collinear:routes-count}}

<a id="reading"></a>

In the finished plot, compare a solid ribbon between neighbours with a dashed ribbon crossing a middle row. Both widths can be read against the row coordinates. The 10,000 bp scale bar helps compare distances along a single row.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord v0.50.0-beta.2. The figure shown below uses a 12 × 8 in canvas at 144 dpi.

{{example:case-collinear}}
