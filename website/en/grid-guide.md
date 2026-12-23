When your question zooms all the way down to individual letters — nucleotides or amino acids across rows — switch to `coord_grid()`. Each row displays one sequence and each column holds one discrete character position, so gaps, substitutions, consensus votes, and sequence logos stay strictly aligned.

## Ordinary grids vs. aligned sequences {#ordinary}

`ggchord` separates two fundamentally different character tables:

- **Ordinary sequence grids** (`as_ggchord_grid()`): unequal sequences start at local column 1 without fabricating homology or padding missing cells.
- **Multiple sequence alignments** (`as_ggchord_alignment()` or `read_aligned_fasta()`): every cell carries an explicit `alignment_id`, an alignment `column`, and either a real 1-based source `pos` or `NA` when the cell is a gap (`-`).

A gap occupies an alignment column, never a source position. Selecting visible rows with `layout_grid()` changes what is drawn without silently rewriting the alignment's underlying denominator.

## Alignment matrix, consensus, logo and line wrapping {#alignment}

Expand an alignment object into a canonical cell table with `alignment_cells()`, map its required roles explicitly in `ggchord()`, and stack `geom_grid()`, `geom_consensus()`, and `geom_logo()`. Use `layout_grid(columns_per_line = ...)` to wrap wide alignments cleanly across multiple display blocks while preserving original column numbers on every block axis.

{{example:grid-basic-alignment}}

Read each visual layer from bottom to top:

1. `geom_grid()` draws coloured nucleotide tiles and observed characters; gaps remain white `-` cells (`pos = NA`).
2. `geom_consensus()` summarizes the majority non-gap residue per column (showing `+` on ties and `-` on all-gap columns).
3. `geom_logo(method = "bits")` stacks letter glyphs by information content (`method = "probability"` or `"count"` are also available).
4. `geom_grid(reference = "Seq1")` can optionally replace residues matching a reference row with middle dots (`·`) while preserving original letters for colouring and queries.

> **Further reading in Data and operations:** See [Character positions and wrapped queries](residue-positions.md) for `read_aligned_fasta()`, `alignment_statistics()`, and `map_alignment_position()` across wrapped blocks, and [Standard data tables](standard-tables.md) for the complete cell schema.

Continue to [Grid tracks, cuts and pairing arcs](grid-annotations.md).

## Flagship figures {#flagships}

Explore a complete 7-sequence real chloroplast DNA alignment with indels, consensus, sequence logo, occupancy bar track, and boundary cuts.

{{flagships:grid-guide}}
