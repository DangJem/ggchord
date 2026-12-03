The teaching reference R is 100 bp long. On a circle, base 100 meets base 1. One row gives ggchord everything it needs to draw that backbone.

## Draw and orient the backbone {#draw}

The reference table supplies the name and length. With the default orientation in `coord_circular()`, base 1 is at twelve o’clock. Follow the ticks clockwise from 25 to 50 to 75 bp.

{{example:puc-backbone}}

## Add annotation while keeping the same origin {#adapt}

The next table adds two genes on R. The plus-strand arrow runs from 12 to 40 bp. The minus-strand arrow runs from 55 back to 32 bp. Their spans overlap, so place them in separate lanes inside the ring.

{{example:first-circular}}

Next, [read feature intervals across the origin](circular-intervals.md), or open [the complete pUC19 map](case-circular.md) to find a specific annotation.
