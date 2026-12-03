Keep the two genomes from the [backbone plot](chord.md). Now ask where their coding intervals fall and which way transcription runs.

## Read one CDS before drawing it {#fields}

Each selected row gives an accession, inclusive start and end, and a strand. In the bundled teaching table, `source_strand` preserves the annotated strand. Pass it as `strand` to the gene layer. On MT108731.1 the first CDS runs from 13,064 to 14,554 bp, a span of 1,491 bases.

## Separate the two strands {#lanes}

The teaching subset for the first two phages contains only plus-strand annotations. Add the bundled OR222515.1, which has four selected genes on each strand. `position_feature_by_strand()` places the strands in local lanes. Compare their arrow tips on the third arc; keep reading positions from its own backbone.

{{example:chord-gene-lanes}}

## Read genes against an alignment {#compare}

Overlay the first observed match. The CDS starting at 13,064 bp precedes the query end of the ribbon, which starts at 26,298 bp. A gene visible beside a ribbon still needs its own annotation or comparison evidence to establish a relationship to a gene on the other sequence.

{{example:first-features}}

Next, draw [point and interval relationships](multi-sequence-links.md) from the same three HSPs.
