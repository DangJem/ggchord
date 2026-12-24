This flagship sequence-grid case visualizes columns **306–365** of the real plant **chalcone synthase (CHS)** protein multiple sequence alignment (`inst/extdata/tutorial/protein-aligned.fasta`, Biopython teaching dataset), demonstrating how `coord_grid()` unites amino-acid biochemical palettes, true evolutionary indels, consensus voting, 4.3-bit protein sequence logos, Shannon conservation bars, and bottom catalytic-motif tracks in one publication-ready figure.

## Compute per-column conservation and catalytic motif tracks {#inputs}

Eight diverse plant CHS paralogs spanning fern (*Equisetum*) and flowering plants (*Ipomoea* and allied angiosperms) are extracted with `alignment_cells()`. Notice columns 306–307, where the seven angiosperm paralogs carry real alignment gaps (`-`) relative to the fern outgroup `Equisetum CHSY`, followed by the ultra-conserved catalytic histidine motif **`HPGGPAILDQVE`** (starting at `His303`, column 319) and the catalytic asparagine loop surrounding **`Asn336`** (column 352). `alignment_statistics()` computes exact per-column Shannon entropy, which is normalized by `log2(20)` into percentage conservation.

{{step:case-grid:source}}

## Complete code and figure {#complete}

The 60-column window wraps into two balanced 30-column blocks (`columns_per_line = 30`). A soft, low-saturation biochemical amino-acid palette keeps dark-charcoal residue glyphs crisp and legible, while `scale_for()` independently scopes the top continuous conservation gradient and the bottom discrete functional-site tile track.

{{example:case-grid}}

> **Further reading:** Learn every Grid building block step by step in [Character and alignment grids](grid-guide.md), [Grid tracks, cuts and pairing arcs](grid-annotations.md), and [Protein alignments, reference diffs and domains](grid-proteins.md).
