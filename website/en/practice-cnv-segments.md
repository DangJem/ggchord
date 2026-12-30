How do you stack bin-level log2 copy ratios, piecewise copy-number segments, diploid reference bands, numeric callout labels, and B-allele frequency (BAF) loss-of-heterozygosity boxes on aligned chromosomes? This **R3** design study demonstrates ggchord's quantitative track primitives (`geom_track_ribbon()`, `geom_track_segment()`, `geom_track_rect()`, `geom_track_point()`, and `geom_track_text()`) in the style of `CNVkit` and `CNVpytor`.

{{figure:practice-cnv-segments}}

## Controlled simulated CNV and BAF inputs {#inputs}

To illustrate the exact multi-layer grammar without misrepresenting synthetic profiles as patient clinical data, the script uses a fixed seed (`set.seed(2026)`) to generate 1-Mb bins across three chromosomes (`Chr1`, `Chr7`, `Chr17`) with three explicit events: a single-copy gain on `Chr1` (`+0.56`), a focal amplification on `Chr7` (`+1.18`), and a hemizygous deletion on `Chr17` (`-0.94`) accompanied by split heterozygous BAF values.

{{step:practice-cnv-segments:inputs}}

## Combining five quantitative track geoms on two bands {#tracks}

The upper track (`cn`, `side = "positive"`) layers a diploid `±0.25` `geom_track_ribbon()` envelope, a dashed zero baseline and thick piecewise copy-number calls via `geom_track_segment()`, bin scatter via `geom_track_point()`, and direct `(pos, y)` event callouts via `geom_track_text()`. The lower track (`baf`, `side = "negative"`) pairs `geom_track_rect()` LOH highlight boxes with bin-level BAF scatter.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R3` (explicitly simulated teaching dataset with `set.seed(2026)`, inspired by `CNVkit` scatter+segment and `CNVpytor` CN/BAF workflows; not patient clinical data).
- **Coordinate domain**: 1-based closed `bp` chromosome coordinates and 1-Mb bins.
- **Related guides**: [Tracks](tracks.md), [Collinear tracks](collinear-tracks.md), and [Scale scope](scale-scope.md).

## Complete code and figure {#complete}

{{example:practice-cnv-segments}}
