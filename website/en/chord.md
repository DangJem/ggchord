Where on each sequence does a match begin? Imagine two numbered strips bent into arcs. The bend lets you see both sequences around one circle, while the numbers still measure positions on each strip separately. First we will draw the strips alone. Then we will add a band for one match and arrows for two genes, so you can see exactly what each new table contributes.

## Place the two references on the circle {#backbones}

The reference table gives the full lengths of A (100 bp) and B (80 bp). `geom_seq_arrow()` draws their backbones. `coord_chord()` places them on arcs, with A taking more space than B.

{{example:first-backbones}}

The large arrowhead marks the end of the path used to draw that backbone. It helps you follow a reference when its position or display direction changes. The small arrows we add later are genes and have their own biological strand.

Find 40 bp on each arc. It is halfway along B and less than halfway along A. A complete length for each reference makes this comparison possible.

## Trace one interval pair {#draw}

Follow the two edges of the ribbon. They delimit 20–40 bp on A and 30–50 bp on B, exactly as written in the single-row connection table.

{{example:first-chord}}

Both endpoints are included: bases 20 through 40 comprise 21 bases. A ribbon uses the two ends on A and the two ends on B. Following its middle alone would lose the difference between a short match and a long one.

## Locate a coding interval {#features}

Keep the ribbon and add a plus-strand gene at 60–75 bp on A and a minus-strand gene at 12–20 bp on B. Compare the arrow tips and read the gene bounds against the same backbone ticks. [Read the gene layer](chord-features.md).

{{example:first-features}}

## Use your own references {#adapt}

Supply `seq_id` and the complete `length` in matching units. Select observations by the same accession strings, including any version suffix. You can tune `angular_gap`, `curvature`, and `group_gap` directly on `coord_chord()`, or summarize dense pairwise matches with `stat_link_bundle()` and `stat_link_density()`.

> **Further reading in Data and operations:** See [Data model and minimal tables](data.md) for required fields, [Explicit mappings and layer grammar](layer-grammar.md) for `ggchord::aes()` positional shorthand, [Sequence layout, windows and groups](multi-sequence-layout.md) for ordering and `seq_groups()`, and [Positions and labels](annotations.md) for gene stacking and labels.

Continue to [strand and gene placement on chord backbones](chord-features.md).

## Flagship figures {#flagships}

Trace homology ribbons, gene arrows, and sequence labels in the full four-genome chord flagship.

{{flagships:chord}}
