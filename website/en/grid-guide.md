When analysis reaches individual nucleotides or amino acids, switch to `coord_grid()`. Each row represents one sequence and each column holds one discrete position, keeping gaps, substitutions, consensus strips, and sequence logos strictly aligned.

## Three ways to feed `coord_grid()` {#ordinary}

`ggchord` keeps unaligned sequences and multiple sequence alignments conceptually distinct, while keeping the plotting call concise:

1. **Ordinary unaligned grids (`as_ggchord_grid()`)**: sequences start at local position 1 without inventing gaps or implying column homology. Pass the resulting typed table straight to `ggchord(cells)`.
2. **Multiple sequence alignments (`as_ggchord_alignment()` or `read_aligned_fasta()`)**: every cell records alignment `column` and either a true 1-based source residue index `pos` or `NA` on gap cells (`-`). Pass the alignment object directly to **`ggchord(aln)`** with zero `aes()`.
3. **Plain untyped data frames**: if you start from a custom `data.frame`, map `aes(seq_id = ..., pos = ..., letter = ...)` (or the 3-slot positional shorthand `ggchord(df, aes(seq_id, pos, letter))`) and pass `alphabet` as a layer parameter on `geom_grid()` when needed — gaps and arbitrary single characters are supported directly.

First inspect an unaligned promoter motif grid using `as_ggchord_grid()` — notice the three unequal rows end cleanly at lengths 12, 10, and 14 with no fabricated dashes:

{{example:grid-unaligned}}

## Alignment matrix, consensus, logo and line wrapping {#alignment}

Now pass a 4-sequence DNA alignment object (`as_ggchord_alignment()`) directly into `ggchord(aln)` and combine `geom_grid()`, `geom_consensus()`, and `geom_logo()`. `layout_grid(columns_per_line = 7)` wraps longer alignments across balanced blocks while preserving exact column ticks.

{{example:grid-basic-alignment}}

Reading from bottom to top in each block:

1. **`geom_grid()`** renders coloured residue cells and explicit gap cells (`-`).
2. **`geom_consensus()`** displays the majority non-gap letter per column (`+` on ties, `-` on all-gap columns).
3. **`geom_logo(method = "bits")`** scales glyph height by Shannon information content (`method = "probability"` and `"count"` are also supported).
4. **`geom_grid(reference = ...)`** switches to dot-diff mode, muting residues matching a focal reference row so mutations stand out immediately.

> **Related topics in Data and operations:** [Character positions and wrapped queries](residue-positions.md) and [Standard data tables](standard-tables.md).

Next: overlay quantitative tracks, source-space motif highlights, staggered restriction cuts, and pairing arcs in [Grid tracks, cuts and pairing arcs](grid-annotations.md).

## Flagship figures {#flagships}

Inspect a 60-column real plant **chalcone synthase (CHS)** protein alignment combining catalytic-site annotations, Shannon-bits sequence logo, conservation track, and soft biochemical residue colouring.

{{flagships:grid-guide}}
