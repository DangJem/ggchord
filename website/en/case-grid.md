This flagship Grid case visualizes columns 335–384 of the bundled real seven-sequence *Opuntia* chloroplast DNA alignment (`inst/extdata/tutorial/opuntia-aligned.fasta`, Biopython teaching dataset), demonstrating how `coord_grid()` integrates wrapped residue matrices, true gaps, ambiguous nucleotides, consensus voting, sequence logos, column tracks, and interbase cuts in one publication-ready figure.

## Inspect real column statistics {#inputs}

`alignment_statistics()` counts observed non-gap bases, gaps, entropy, and consensus letters for every column before wrapping. Notice column 343 where five of seven sequences carry a real gap, and column 346 where a tie between A and T produces `+` in the consensus row.

{{step:case-grid:source}}

## Complete code and figure {#complete}

The 50-column window wraps cleanly into two 25-column blocks (`columns_per_line = 25`), each repeating the sequence logo, occupancy bar track, residue grid, consensus row, and original column numbers.

{{example:case-grid}}

> **Further reading:** Learn the Grid building blocks step by step in [Character and alignment grids](grid-guide.md) and [Grid tracks, cuts and pairing arcs](grid-annotations.md).
