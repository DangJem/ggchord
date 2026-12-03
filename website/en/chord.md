Start with two illustrative sequences. Each arc measures positions along one reference.

## Place the two references on the circle {#backbones}

The reference table gives the full lengths of A (100 bp) and B (80 bp). `geom_seq()` draws their backbones. `coord_chord()` places them on arcs, with A taking more space than B.

{{example:first-backbones}}

Find 40 bp on each arc. It is halfway along B and less than halfway along A. A complete length for each reference makes this comparison possible.

## Trace one interval pair {#draw}

Follow the two edges of the ribbon. They delimit 20–40 bp on A and 30–50 bp on B, exactly as written in the single-row connection table.

{{example:first-chord}}

## Locate a coding interval {#features}

Keep the ribbon and add a plus-strand gene at 60–75 bp on A and a minus-strand gene at 12–20 bp on B. Compare the arrow tips and read the gene bounds against the same backbone ticks. [Read the gene layer](chord-features.md).

{{example:first-features}}

## Use your own references {#adapt}

Supply `accver` and the complete `length` in matching units. Select observations by the same accession strings, including any version suffix. The [data tables](data.md) show these fields side by side. Continue to [strand and gene placement](chord-features.md).
