How do you render a complete quadripartite plant chloroplast genome (`LSC`, `IRb`, `SSC`, `IRa`) with strand-separated genes colored by photosynthetic module, concentric `1 kb` GC content and GC skew tracks, and an internal inverted-repeat ribbon linking `IRb` and `IRa`? This **R1** practice case builds the complete *Arabidopsis thaliana* plastome directly from NCBI RefSeq `NC_000932.1` (`154,478 bp`, Public Domain).

{{figure:practice-arabidopsis-chloroplast}}

## Quadripartite architecture and `1 kb` sequence composition {#inputs}

From the `NC_000932.1` reference sequence and GenBank annotation, the `154,478 bp` circle partitions into the Large Single Copy (`LSC`, `1`-`84,170 bp`), Inverted Repeat B (`IRb`, `84,171`-`110,434 bp`), Small Single Copy (`SSC`, `110,435`-`128,214 bp`), and Inverted Repeat A (`IRa`, `128,215`-`154,478 bp`), paired with `122` curated chloroplast genes and `155` non-overlapping `1 kb` windows of GC content deviation (from the `36.3%` plastome mean) and GC skew `(G - C) / (G + C)`.

{{step:practice-arabidopsis-chloroplast:inputs}}

## Concentric gene rings, quantitative tracks, and inverted-repeat ribbon {#plot}

`geom_seq_region()` paints the four quadripartite domains on the main ring while two strand-specific `geom_gene()` layers (`position_offset(4.2)` and `position_offset(-4.2)`) share one `scale_for(..., layers = c("cp_genes_plus", "cp_genes_minus"))` palette across `+` and `-` strands. Inside the ring, `geom_track_area()` reveals the symmetric GC-rich rRNA operons within `IRb` and `IRa`, `geom_track_col(bounds = "clip")` displays signed GC skew, and `geom_link_ribbon(..., position = position_offset_ends(offset = -24, offset2 = -24))` connects the exact `26,264 bp` reverse-complement repeat pair across the hollow center.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (gene coordinates, inverted-repeat boundaries, and `1 kb` GC% / GC skew windows derived directly from NCBI RefSeq `NC_000932.1` [Public Domain]; Sato et al. 1999 *DNA Research* 6:283-290).
- **Coordinate domain**: 1-based closed circular genomic intervals (`domain_type = "cell"`, `154,478 bp`, starting at `12` o'clock via `coord_circular(start_angle = 0)`).
- **Related guides**: [Human mitochondrial genome (rCRS)](practice-human-mtdna.md), [Circular maps](circular.md), and [Scales and legends](scale-scope.md).

## Complete code and figure {#complete}

{{example:practice-arabidopsis-chloroplast}}
