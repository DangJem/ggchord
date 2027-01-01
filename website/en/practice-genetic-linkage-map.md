How do you compare genetic linkage maps measured in continuous centiMorgans (`0.0` to fractional map lengths in `cM`)—showing both the whole-genome translocation matrix and cross-chromosome marker links without faking integer base pairs? This **R1** practice case reproduces the classic *Helianthus annuus* vs *H. petiolaris* sunflower linkage map comparison from `syntR` (MIT; Ostevik et al., *Molecular Ecology Resources* 2020, `20:1010–1021`) using `ggchord`'s continuous `domain_type = "point"` domain.

{{figure:practice-genetic-linkage-map}}

## Continuous `cM` inputs and zero-origin coordinates {#inputs}

The bundled files `inst/extdata/practice/syntr_sunflower_maps.tsv.gz` (`1,063` shared genetic markers) and `inst/extdata/practice/syntr_sunflower_lengths.tsv` come directly from `syntR` v1.0. Declaring `domain_type = "point"` in `as_ggchord_seq()` keeps every fractional centiMorgan length (`63.68` to `135.81 cM`) and zero-origin marker position (`0.0 cM` on *H. petiolaris*) exact without discrete 1-based cell shifts.

{{step:practice-genetic-linkage-map:inputs}}

## Dual-view dot plot and translocation triad {#plot}

Panel A projects all `6 × 6` linkage groups onto `coord_dotplot()` with `geom_dotplot_point()`, where diagonals reveal collinear chromosomes (`Ann08/Pet8`, `Ann09/Pet9`, `Ann15/Pet15`) and broken blocks expose the three-chromosome reciprocal translocation. Panel B isolates `Ann12`, `Ann16`, and `Ann17` against `Pet12_16`, `Pet16_17`, and `Pet17` in `coord_collinear()` using `seq_groups()`, `geom_site()` marker ticks, and `geom_link_line()` curves combined into one figure with `ggchord_fusion()`.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original `syntR` v1.0 MIT sunflower genetic map tables; Ostevik et al. 2020).
- **Coordinate domain**: continuous zero-based genetic distance (`domain_type = "point"`, real values in `[0, length]`).
- **Related guides**: [Dot plots](dotplot.md), [Collinear synteny](collinear.md), and [Fusion layouts](fusion.md).

## Complete code and figure {#complete}

{{example:practice-genetic-linkage-map}}
