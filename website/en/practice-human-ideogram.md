How do you draw cytogenetic chromosome ideograms with standard ISCN Giemsa staining bands, hourglass centromere constrictions (`acen`), and landmark clinical gene pins using only generic geometric shapes rather than dedicated chromosome-specific geoms? This **R1** practice case renders six human GRCh38 chromosomes (`chr1`, `chr6`, `chr7`, `chr11`, `chr17`, `chrX`) directly from UCSC `cytoBandIdeo` (Public Domain), demonstrating that ggchord's existing shape presets (`block`, opposing `triangle`, and `lollipop`) cover cytogenetic ideogram grammar cleanly.

{{figure:practice-human-ideogram}}

## GRCh38 Giemsa bands and landmark clinical loci {#inputs}

The `255` GRCh38 cytobands (`gneg`, `gpos25`, `gpos50`, `gpos75`, `gpos100`, `gvar`, and `acen`) define the full physical chromosome lengths (`57`-`249 Mb`), while twelve curated RefSeq loci (`MTHFR`, `PCSK9`, `HLA-A`, `ESR1`, `EGFR`, `CFTR`, `HBB`, `ATM`, `TP53`, `BRCA1`, `DMD`, `F8`) mark clinically important disease genes across seven functional categories.

{{step:practice-human-ideogram:inputs}}

## Composing hourglass centromeres and locus lollipops with generic shapes {#plot}

Ordinary Giemsa bands use `geom_feature(shape = "block", position = position_offset(0))`, while the `p`-arm (`+`) and `q`-arm (`-`) halves of each `acen` centromere use `geom_feature(shape = "triangle", position = position_offset(0))` so their apices meet at the exact centromere midpoint—forming an authentic hourglass pinch while sharing one `scale_for(..., layers = c("cytobands", "centromeres"))` Giemsa legend. Above each chromosome, `geom_site(shape = "lollipop")` and `geom_site_label()` pin each locus cleanly alongside a `50 Mb` `annotation_seq_scalebar()`.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (exact GRCh38 band coordinates and Giemsa stains from UCSC `cytoBandIdeo` [Public Domain] paired with GRCh38 RefSeq landmark gene midpoints).
- **Coordinate domain**: 1-based closed genomic intervals (`domain_type = "cell"`, `83.3`-`248.96 Mb` across six human chromosomes).
- **Related guides**: [Collinear layouts](collinear.md), [Features and shapes](feature-shapes.md), and [Scales and legends](scale-scope.md).

## Complete code and figure {#complete}

{{example:practice-human-ideogram}}
