How do you inspect a single pairwise `PAF` alignment file from three complementary angles—alignment diagonals, collinear synteny ribbons, and binned alignment coverage—while guaranteeing exact coordinate conservation across panels? This **R1** practice case reads `inst/extdata/tutorial/emales-pair.paf` (`gggenomes` MIT) directly with `read_paf()` (inspired by `pafr` and `D-GENIES` workflows).

{{figure:practice-paf-multiview}}

## Direct `read_paf()` import and coordinate provenance {#inputs}

`read_paf()` parses the raw 0-based half-open `PAF` records into 1-based closed interval endpoints (`start`, `end`, `start2`, `end2`), preserving reported `identity_pct`, relative inversion orientation (`strand2`), and exact reference lengths inside `attr(links, "ggchord_import")$sequences` (`BVI_023A` `19,600 bp` and `Cflag_017A` `21,485 bp`).

{{step:practice-paf-multiview:inputs}}

## Shared-input dot plot, collinear ribbons, and coverage {#panels}

The left panel plots all `11` PAF blocks on `coord_dotplot()` via `geom_dotplot_segment()`, immediately exposing the large central inversion (downward diagonal) and terminal inverted repeats (four corners). The right panel projects the exact same `links` table onto `coord_collinear()` with `geom_link_ribbon()`, flanked externally by `500-bp` `stat_coverage()` tracks (`empty_domain = "drop"`) on `BVI_023A` (top) and `Cflag_017A` (bottom).

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (verbatim `inst/extdata/tutorial/emales-pair.paf`, `gggenomes` MIT).
- **Coordinate domain**: 1-based closed `bp` converted automatically from 0-based half-open PAF by `read_paf()`.
- **Related guides**: [Alignment dot plots](dotplot.md), [Collinear plots](collinear.md), and [Fusion composition](fusion.md).

## Complete code and figure {#complete}

{{example:practice-paf-multiview}}
