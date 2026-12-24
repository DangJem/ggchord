When analysis reaches individual nucleotides or amino acids, switch to `coord_grid()`. Each row represents one sequence and each column holds one discrete alignment position, keeping gaps, substitutions, consensus strips, and sequence logos strictly aligned.

## Ordinary grids vs. aligned sequences {#ordinary}

`ggchord` keeps two distinct tabular concepts separate:

- **Ordinary sequence grids** (`as_ggchord_grid()`): unaligned sequences start at local position 1 without inventing gaps or implying column homology.
- **Multiple sequence alignments** (`as_ggchord_alignment()` or `read_aligned_fasta()`): every cell records `alignment_id`, alignment `column`, and either a true 1-based source residue index `pos` or `NA` when the cell is a gap (`-`).

A gap occupies a display column without owning a source coordinate. Filtering visible rows with `layout_grid()` changes what appears on screen without altering the alignment's underlying coordinates.

## Alignment matrix, consensus, logo and line wrapping {#alignment}

Expand an alignment with `alignment_cells()`, map its structural columns in `ggchord()`, and combine `geom_grid()`, `geom_consensus()`, and `geom_logo()`. `layout_grid(columns_per_line = ...)` wraps long alignments cleanly across multiple blocks while preserving exact column ticks.

{{example:grid-basic-alignment}}

Reading from bottom to top:

1. **`geom_grid()`** renders coloured residue cells and explicit white gap cells (`-`).
2. **`geom_consensus()`** displays the majority non-gap letter per column (`+` on ties, `-` on all-gap columns).
3. **`geom_logo(method = "bits")`** scales glyph height by Shannon information content (`method = "probability"` and `"count"` are also supported).
4. **`geom_grid(reference = ...)`** switches to dot-diff mode, muting residues that match a chosen reference row so mutations jump out immediately.

> **Related topics in Data and operations:** [Character positions and wrapped queries](residue-positions.md) and [Standard data tables](standard-tables.md).

Next: [Grid tracks, cuts and pairing arcs](grid-annotations.md).

## Flagship figures {#flagships}

Inspect a 60-column real plant **chalcone synthase (CHS)** protein alignment combining catalytic-site annotations, Shannon-bits sequence logo, conservation track, and soft biochemical residue colouring.

{{flagships:grid-guide}}
