How do you align an external `ggplot2` phylogenetic tree on the left, a multi-sequence `ggchord` gene-cluster synteny plot in the middle, and a discrete-row `ggplot2` gene-attribute heatmap on the right so that every species row shares the exact same physical vertical center? This **R2** practice case demonstrates `layout_fusion_grid(align_rows = ...)` on five fungal burnettramic acid (`bua`) biosynthetic gene clusters (`clinker` MIT; Gilchrist & Chooi 2021).

{{figure:practice-phylo-cluster-fusion}}

## Phylogenetic ordering and protein-length summary {#inputs}

The five fungal clusters (*A. burnettii*, *A. alliaceus*, *A. mulundensis*, *A. versicolor*, and *P. vexata*) are ordered from top to bottom by core-homolog similarity, giving explicit rectangular cladogram segments (`y = 5..1`) for Panel A and an eight-family `log10(aa_len)` presence/length matrix (with `NA` for absent or off-scaffold homologs) for Panel C.

{{step:practice-phylo-cluster-fusion:inputs}}

## Cross-panel physical row-center alignment {#plot}

`layout_fusion_grid(align_rows = list(c("clusters", "tree", "heat")))` measures the physical millimetre row centers of the horizontal `coord_collinear()` reference panel (`clusters`), harmonizes top and bottom margins across panels that have taller rotated axis ticks, automatically matches discrete `y` levels (`rev(seqs)`) on `heat`, and locks both external `ggplot2` panels (`tree` and `heat`) to the exact same vertical row coordinates while `guides = "collect"` consolidates all three legends along the bottom.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R2` (derived from the five MIT fungal GenBank records in `clinker/examples/` with protein lengths and pairwise identity extracted directly from the bundled records).
- **Coordinate domain**: Continuous cladogram distance (`tree`), 1-based closed genomic intervals (`clusters`, `domain_type = "cell"`), and discrete species × gene-family matrix (`heat`) fused in physical millimetres via `layout_fusion_grid(align_rows = ...)`.
- **Related guides**: [Fungal burnettramic acid BGC comparison](practice-bgc-clusters.md), [Fusion layouts](fusion.md), and [Scales and legends](scale-scope.md).

## Complete code and figure {#complete}

{{example:practice-phylo-cluster-fusion}}
