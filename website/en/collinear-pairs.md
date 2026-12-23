Some biological questions require looking at both strands of a DNA molecule at once — for example, tracing complementary oligonucleotides, primer binding sites, or staggered restriction overhangs with explicit 5′ and 3′ ends. In `coord_collinear()`, `layout_pair()` splits a reference into two coordinated parallel tracks representing the first and second strand members while keeping one shared source coordinate system.

## Prepare complementary strands and polarity ends {#pair-complement}

Start from a single 18 bp DNA sequence. `as_ggchord_residues(..., pair = "complement")` expands the observed top strand (`pair_member = "first"`) together with its Watson–Crick complement (`pair_member = "second"`), preserving case and ambiguous nucleotides. Adding `layout_pair()` places both members symmetrically across the backbone axis, and `annotation_seq_ends()` automatically labels the antiparallel 5′ and 3′ ends from the observed nucleotide alphabet.

{{example:collinear-pair-strands}}

Notice how the EcoRI cleavage event (`boundary = 7`, `boundary2 = 11`) marks the exact interbase boundaries between bases 7–8 on the first strand and 11–12 on the second strand without inventing synthetic residue positions.

## Assign layers with `pair_member` {#pair-member}

Once `layout_pair()` is active on a reference, every single-strand annotation layer (`geom_seq()`, `geom_gene()`, `geom_feature()`, `geom_primer()`, `geom_site()`, `geom_residue()`) must identify whether it belongs to `"first"`, `"second"`, or `"both"` via the `pair_member` parameter or aesthetic mapping. Omitting `pair_member` raises an error so an unattributed annotation is never silently placed on the wrong strand.

You can also swap display order with `layout_pair(order = c("second", "first"))` or pass an explicit second sequence via `as_ggchord_residues(..., pair = second_seq, pair_order = "reverse")` when inspecting mismatched duplexes.

> **Further reading in Data and operations:** See [Coordinates, units and identity](coordinates-identity.md) for interbase boundary rules (`0..length`), and [Sequence layout, windows and groups](multi-sequence-layout.md) for combining paired strands with display windows and orientation flips.

Continue to the [four-genome collinear case](case-collinear.md).
