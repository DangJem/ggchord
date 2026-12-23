Where would you put a feature that begins near the end of a plasmid and continues near its beginning? On a circular molecule those two places touch. We choose one base as the origin so that every feature can still have an address. Start with a small circle called R: its last base, 100, is right beside base 1. First find the origin and read the ticks. Then we can add genes to those positions.

## Draw and orient the backbone {#draw}

The reference table supplies the name and length. With the default orientation in `coord_circular()`, base 1 is at twelve o’clock. Follow the ticks clockwise from 25 to 50 to 75 bp.

{{example:puc-backbone}}

## Add annotation while keeping the same origin {#adapt}

The next table adds two genes on R. The plus-strand arrow runs from 12 to 40 bp. The minus-strand arrow runs from 55 back to 32 bp. Their spans overlap, so place them in separate lanes inside the ring.

{{example:first-circular}}

Between 32 and 40 you can see both arrows at once. Draw an imaginary line from the centre through one of those bases: it passes through two features on the same reference. Moving one arrow closer to the centre separates their shapes while keeping that position common to both.

Next, [read feature intervals across the origin](circular-intervals.md), explore [primer sites and restriction cuts](circular-cuts.md), or scale up to [concentric multi-ring circular maps](circular-rings.md).

> **Further reading in Data and operations:** See [Feature shapes with `shape_spec()`](feature-shapes.md) for custom arrow and marker profiles, [Positions and labels](annotations.md) for lane stacking and callouts, and [Quantitative tracks](tracks.md) for circular signal bands.

## Flagship figures {#flagships}

Explore both sides of `coord_circular()`: the high-density single-ring [pETDuet-1 plasmid flagship](plasmid-duet.md), the simpler [pUC19 teaching map](case-circular.md), and the concentric four-genome [multi-ring circular flagship](case-circular-rings.md).

{{flagships:circular}}
