Some biological questions require looking at both strands of a DNA molecule at once — for example, tracing complementary oligonucleotides, primer binding sites, or staggered restriction overhangs with explicit 5′ and 3′ ends. In `coord_collinear()`, `layout_pair()` splits a reference into two coordinated parallel tracks representing the first and second strand members while keeping one shared source coordinate system.

## Prepare complementary strands and polarity ends {#pair-complement}

Start from a single 18 bp DNA sequence. `as_ggchord_residues(..., pair = "complement")` expands the observed top strand (`pair_member = "first"`) together with its Watson–Crick complement (`pair_member = "second"`), preserving case and ambiguous nucleotides. Because `as_ggchord_residues()` returns a canonical residue table (`ggchord_residue_df`), `geom_residue(data = bases, inherit.aes = FALSE)` reads `seq_id`, `pos`, `letter`, `alphabet`, and `pair_member` automatically. Adding `layout_pair()` places both members symmetrically across the axis, and `annotation_seq_ends()` automatically labels the antiparallel 5′ and 3′ ends.

{{example:collinear-pair-strands}}

Notice how the EcoRI cleavage event (`boundary = 7`, `boundary2 = 11`) marks the exact interbase boundaries between bases 7–8 on the first strand and 11–12 on the second strand without inventing synthetic residue positions.

## Assign layers with `pair_member` {#pair-member}

Once `layout_pair()` is active on a reference, backbone and annotation layers follow one clear attribution rule:

- **Backbone layers (`geom_seq()` / `geom_seq_arrow()`)** draw **both** strand paths by default when `pair_member` is omitted (pass `pair_member = "first"` or `"second"` if you want only one line, or `shape = "none"` when showing residue tiles alone as above).
- **Single-strand annotation layers (`geom_gene()`, `geom_feature()`, `geom_primer()`, `geom_site()`, `geom_residue()`)** must identify whether each mark belongs to `"first"`, `"second"`, or `"both"` via the `pair_member` parameter or aesthetic mapping (carried automatically by `as_ggchord_residues(..., pair = "complement")`). Omitting `pair_member` on an unattributed annotation layer raises an error so no feature is silently placed on the wrong strand.

You can also swap display order with `layout_pair(order = c("second", "first"))` or pass an explicit second sequence via `as_ggchord_residues(..., pair = second_seq, pair_order = "reverse")` when inspecting mismatched duplexes.

> **Further reading in Data and operations:** See [Coordinates, units and identity](coordinates-identity.md) for interbase boundary rules (`0..length`), and [Sequence layout, windows and groups](multi-sequence-layout.md) for combining paired strands with display windows and orientation flips.

Next: switch to vertical columns, align rows on a homologous `anchor` gene, and add shared axes and scalebars in [Vertical columns, anchor alignment and shared rulers](collinear-alignment.md).
