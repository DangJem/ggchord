How do you showcase a conserved plant enzyme active site without losing real evolutionary indels, quantitative conservation, or crisp biochemical readability? Start directly from the finished **60-column chalcone synthase (CHS) catalytic alignment** below, then trace how each layer stacks together cleanly.

{{figure:case-grid}}

**Quick reading route:** Read across the two wrapped `30`-column blocks covering columns **`306–365`** of `inst/extdata/tutorial/protein-aligned.fasta`. Spot the real angiosperm deletion gap at columns `306–307` relative to fern outgroup `Equisetum CHSY`, trace the invariant catalytic histidine motif **`HPGGPAILDQVE`** starting at `His303` (column `319`), and inspect the bottom catalytic-site bar marking **`Asn336`** (column `352`).

## Compute per-column conservation and catalytic motif tracks {#inputs}

Eight diverse plant CHS paralogs spanning fern (*Equisetum*) and angiosperms (*Ipomoea* and allies) are unpacked via `alignment_cells()`. `alignment_statistics()` calculates exact per-column Shannon entropy, normalized by `log2(20)` into percentage conservation.

{{step:case-grid:source}}

## Core alignment matrix, consensus, and 4.3-bit logo {#grid-core}

A soft, low-saturation biochemical palette keeps dark charcoal residue letters crisp and legible while `geom_consensus()` and `geom_logo(method = "bits")` stack cleanly above every alignment tile.

{{snippet:case-grid:grid-core}}

## Scoped conservation and catalytic-motif tracks {#tracks-layout}

Two independent tracks attach above and below each `30`-column block (`columns_per_line = 30`): a continuous Shannon conservation gradient on top (`tracks = "conservation"`) and a discrete catalytic-site colour bar underneath (`tracks = "motif"`), isolated cleanly with `scale_for()`.

{{snippet:case-grid:tracks-layout}}

## Complete code and figure {#complete}

{{example:case-grid}}
