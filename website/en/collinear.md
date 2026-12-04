If you want to know which of two matches comes first along a genome, lay the sequences on parallel rows. Imagine writing the two sequences on separate strips of paper, each with its own ruler. A band joins the places that match. Start with the same observation as in the [chord diagram](chord.md); the straight rows make it easier to see what happens when a second band is added.

## Find one interval pair on two rows {#draw}

`coord_collinear()` places each reference on its own line. A extends to 100 bp and B to 80 bp. Follow the band from 20–40 bp on A to 30–50 bp on B.

{{example:views-collinear}}

## Add a narrower interval pair {#adapt}

The second row joins 70–75 bp on A to 10–15 bp on B. Its six-base span on each reference makes it visibly narrower than the first band.

{{example:first-collinear}}

Read A from low to high: the wide match comes first, then the narrow match. Now read B in the same way: the narrow match comes first. The crossing tells you about the order of these two matches in this layout. To determine the strand of either individual alignment, look up that row's strand fields.

## Read nonadjacent rows {#neighbours}

In the [four-genome case](case-collinear.md), one layer connects adjacent rows and another draws longer-range relations. Trace both ends of an outer ribbon back to their own rows. If a row is reversed or moved, use its accession and tick labels to relocate each endpoint.

Compare [equal visual lengths](multi-sequence-layout.md#length), then read these matches on [radial spokes](radial-synteny.md).
