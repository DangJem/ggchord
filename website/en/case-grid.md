This flagship sequence-grid case visualizes columns **306–365** of the real plant **chalcone synthase (CHS)** protein multiple sequence alignment (`inst/extdata/tutorial/protein-aligned.fasta`, Biopython teaching dataset), demonstrating how `coord_grid()` unites amino-acid biochemical palettes, true evolutionary indels, consensus voting, 4.3-bit protein sequence logos, Shannon conservation bars, and bottom catalytic-motif tracks in one publication-ready figure.

## Compute per-column conservation and catalytic motif tracks {#inputs}

Eight diverse plant CHS paralogs spanning fern (*Equisetum*) and flowering plants (*Ipomoea* and allied angiosperms) are extracted with `alignment_cells()`. Notice columns 306–307, where the seven angiosperm paralogs carry real alignment gaps (`-`) relative to the fern outgroup `Equisetum CHSY`, followed by the ultra-conserved catalytic histidine motif **`HPGGPAILDQVE`** (starting at `His303`, column 319) and the catalytic asparagine loop surrounding **`Asn336`** (column 352). `alignment_statistics()` computes exact per-column Shannon entropy, which is normalized by `log2(20)` into percentage conservation.

{{step:case-grid:source}}

## Core alignment matrix, consensus and 4.3-bit logo {#grid-core}

A soft, low-saturation biochemical amino-acid palette keeps dark-charcoal residue glyphs crisp and legible while `geom_consensus()` and `geom_logo(method = "bits")` stack cleanly above the alignment cells.

{{snippet:case-grid:grid-core}}

## Scoped conservation and catalytic-motif tracks {#tracks-layout}

Two independent tracks attach above and below each wrapped 30-column block (`columns_per_line = 30`): a continuous Shannon conservation gradient on top (`tracks = "conservation"`) and a discrete catalytic-site colour bar on the bottom (`tracks = "motif"`), separated cleanly with `scale_for()`.

{{snippet:case-grid:tracks-layout}}

## Complete code and figure {#complete}

{{example:case-grid}}

> **Further reading:** Learn every Grid building block step by step in [Character and alignment grids](grid-guide.md), [Grid tracks, cuts and pairing arcs](grid-annotations.md), and [Protein alignments, reference dot-diff and logo methods](grid-proteins.md).
