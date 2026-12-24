Because every cell in `coord_grid()` retains both its alignment `column` and its true 1-based source position `pos`, you can layer quantitative column tracks, source-space motif frames, interbase restriction cuts, and intramolecular pairing arcs directly onto a residue alignment.

## Column tracks, source-space motifs, cuts and pairing arcs {#overlays}

Pass the alignment directly into `ggchord(aln)`. Above the matrix, `alignment_statistics()` computes per-column non-gap occupancy for a top bar track (`geom_track_col()`). Inside the matrix, three distinct overlays demonstrate both coordinate spaces side by side:

- **Source-space motif highlight (`coord_space = "source"`)**: `geom_feature()` frames bases `3..6` of `Mut2` (`AA-TC`); notice how the teal frame automatically stretches across `Mut2`'s internal gap at column 5!
- **Column-space cleavage (`coord_space = "column"`)**: `geom_cuts()` marks a staggered cut on `Ref` between columns 2 and 6.
- **Column-space pairing arc (`route = "arc"`)**: `geom_link_line()` connects columns 2 and 7 on `Ref` with a clean intramolecular arc.

{{example:grid-cuts-arcs}}

## Choosing `coord_space = "column"` vs. `"source"` {#spaces}

Overlay layers (`geom_feature()`, `geom_gene()`, `geom_primer()`, `geom_site()`, `geom_cuts()`, `geom_link_line()`, `geom_link_ribbon()`) accept two explicit coordinate spaces on a grid:

- **`coord_space = "column"`** addresses discrete alignment columns directly — ideal for consensus motifs, alignment-wide secondary structure, or column-indexed statistics.
- **`coord_space = "source"`** addresses a sequence's own gap-free 1-based coordinates (`pos`) and projects them cleanly across any internal alignment gaps automatically.

Intramolecular arcs (`route = "arc"`) link positions within a single wrap block; straight or curved cross-row links connect different rows in the same block. Links spanning separate wrap blocks fail loudly rather than drawing misleading broken lines across block breaks.

> **Related topics in Data and operations:** [Quantitative tracks](tracks.md) and [Scale scope](scale-scope.md).

Next: inspect 20-amino-acid protein alignments, reference dot-diff mode, and logo height methods in [Protein alignments, reference dot-diff and logo methods](grid-proteins.md).
