How do you contrast canonical exon-inclusion splice junctions against alternative exon-skipping junctions on the same gene model alongside RNA-seq read depth? This **R3** design study demonstrates directional same-sequence arcs (`geom_link_line()` with `side = "positive"` / `"negative"` and `arc_scale = "sqrt"`) combined with `geom_feature()` exon models and `geom_track_area()` coverage (in the style of `ggsashimi`).

{{figure:practice-splice-sashimi}}

## Exon model, coverage, and directional splice junctions {#inputs}

Two conditions (`Control` and `SRSF1_KD`) share the same five-exon `12-kb` locus (`Exon 3` marked in amber as the cassette exon). Canonical adjacent-exon inclusion junctions (`Exon 1–2`, `2–3`, `3–4`, `4–5`) are routed above the gene (`side = "positive"`), whereas the `Exon 2–4` skipping junction is routed underneath (`side = "negative"`), with stroke thickness mapped directly to supporting junction read counts.

{{step:practice-splice-sashimi:inputs}}

## Balanced sub-linear arc heights with `arc_scale = "sqrt"` {#plot}

Setting `arc_scale = "sqrt"` compresses the height ratio between long exon-skipping spans and short adjacent introns cleanly (a `4×` wider span produces a `2×` taller arc rather than `4×`), keeping both short and long splice junctions legible inside compact publication panels.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R3` (controlled teaching RNA-seq coverage and junction-count dataset illustrating alternative cassette exon skipping, inspired by `ggsashimi` Garrido-Martín et al. 2018).
- **Coordinate domain**: 1-based closed `bp` (`1..12,000 bp`).
- **Related guides**: [Collinear plots](collinear.md), [Collinear features](collinear-features.md), and [Collinear tracks](collinear-tracks.md).

## Complete code and figure {#complete}

{{example:practice-splice-sashimi}}
