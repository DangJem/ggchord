How do you compare genome-wide genetic differentiation ($F_{\mathrm{ST}}$) and two-population nucleotide diversity ($\pi$) across all nineteen chromosomes of a tree genome on independent quantitative scales? This **R1** practice case reproduces the *Liriodendron chinense* Eastern China (`CE`) versus Western China (`CW`) population genetics landscape from `RIdeogram` (Artistic-2.0), derived from Chen et al. (*Nature Plants* 2019, DOI `10.1038/s41477-018-0323-6`).

{{figure:practice-liriodendron-popgen}}

## Source data and window coordinates {#inputs}

The inputs `inst/extdata/practice/liriodendron_karyotype.tsv.gz`, `liriodendron_fst_ce_cw.tsv.gz`, and `liriodendron_pi_ce_cw.tsv.gz` carry all `19` chromosomes (`1.75 Gb` total) and `1,196` sliding windows (`2 Mb` width, `1 Mb` step, 1-based closed `bp`, zero overhanging windows). Each sliding window is anchored at its integer 1-based midpoint `pos = (Start + End) %/% 2L`, and the two populations (`CE` and `CW`) are stacked into long form so one track band plots both curves cleanly.

{{step:practice-liriodendron-popgen:inputs}}

## Independent concentric quantitative tracks {#tracks}

Two outer bands attach via `layout_track(side = "positive")`: the inner teal band renders $F_{\mathrm{ST}}$ (`0` to `0.16`) with `geom_track_area()`, while the outer band overlays Eastern China (`#D95F02`) and Western China (`#2B6CB0`) $\pi$ (`0` to `0.0052`) with `geom_track_line()`. Separate `scale_for(..., tracks = ...)` calls isolate the two numeric y-axes and legends cleanly.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original `RIdeogram` v0.2.2 population-genetics tables, Artistic-2.0; Chen et al., *Nature Plants* 2019).
- **Coordinate domain**: 1-based closed `bp` chromosome lengths and `2 Mb` sliding windows.
- **Related guides**: [Chord tracks](chord-tracks.md), [Tracks](tracks.md), and [Scale scope](scale-scope.md).

## Complete code and figure {#complete}

{{example:practice-liriodendron-popgen}}
