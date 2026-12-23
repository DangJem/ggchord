This flagship circular case places four real bacteriophage genomes from `genome_comparison_example` on two concentric rings, overlays all 266 recorded CDS arrows and window-computed GC% tracks on each ring, and connects cross-ring BLASTN alignments across the inter-ring corridor.

## Assign genomes to rings and compute GC% tracks {#inputs}

`MT108731.1` and `MT118296.1` form the outer ring, while `OQ646790.1` and `OR222515.1` form the inner ring. Cross-ring BLASTN alignments retain their original ascending intervals, strand evidence, and sequence identity percentages. Windowed GC% is calculated directly from each genome's recorded nucleotide string in 1,200 bp bins.

{{step:case-circular-rings:source}}

## Complete code and figure {#complete}

Outer labels sit outside the outer GC% track, while inner labels sit cleanly inside the inner ring (`label_fixed(side = "negative", ...)`), leaving the cross-ring corridor uncluttered for the eight homology ribbons.

{{example:case-circular-rings}}

> **Further reading:** Review ring allocation and crossing diagnostics in [Multi-ring circular maps](circular-rings.md), and scoped scales in [Scale scope](scale-scope.md).
