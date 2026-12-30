How do you compare genome-wide association signals (`-log10(P)`) across multiple traits simultaneously on a compact circular chromosome map without discarding background markers? This **R1** practice case renders all `44,579` autosomal and X-chromosome SNPs from the `pig60K` three-trait GWAS dataset distributed with `rMVP` v1.4.6 (Apache-2.0; Yin et al., *Genomics, Proteomics & Bioinformatics* 2021).

{{figure:practice-gwas-manhattan}}

## Source data and SNP coordinates {#inputs}

The file `inst/extdata/practice/rmvp_pig60k.rds` holds the complete `pig60K` summary table (`44,580` markers across three traits). Chromosome `Y` contains only a single marker in `pig60K` and is omitted explicitly; chromosomes `1`–`18` and `X` retain their observed marker span (`max(Position)` in `bp`). Every marker is transformed to `-log10(P)`, and genome-wide significant peaks (`P < 5e-8`) are split for red emphasis without dropping any background point.

{{step:practice-gwas-manhattan:inputs}}

## Three concentric Manhattan tracks {#tracks}

Three stacked outer bands (`t1`, `t2`, `t3`) attach via `layout_track(side = "positive")` around `coord_chord()`. Each trait owns its own `scale_y_continuous()` and alternating odd/even chromosome colour palette via `scale_for()`, while overlaid red points highlight `P < 5e-8` hits across traits `1`, `2`, and `3`.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original `rMVP` v1.4.6 `pig60K` Apache-2.0 summary table; Yin et al. 2021).
- **Coordinate domain**: 1-based genomic SNP `Position` (`bp`); no down-sampling or p-value alteration applied.
- **Related guides**: [Chord tracks](chord-tracks.md), [Tracks](tracks.md), and [Scale scope](scale-scope.md).

## Complete code and figure {#complete}

{{example:practice-gwas-manhattan}}
