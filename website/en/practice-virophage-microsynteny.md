How do you combine whole-genome nucleotide similarity ribbons, stranded protein-coding genes, terminal inverted repeats (TIRs), integrated retrotransposons, and per-genome GC content into one aligned microsynteny figure? This **R1** practice case reproduces the six endogenous virophage genomes (`EMALE01`) study from `gggenomes` v1.2.0 (MIT), originally published in Hackl et al. (*eLife* 2021, DOI `10.7554/eLife.62622`).

{{figure:practice-virophage-microsynteny}}

## Source data and 0-based to 1-based conversion {#inputs}

All six tables (`gggenomes_emale_seqs.tsv.gz`, `genes`, `ava`, `tirs`, `ngaros`, and `gc`) come verbatim from `gggenomes` (MIT). Because the 50-bp GC windows (`gggenomes_emale_gc.tsv.gz`) use 0-based half-open intervals `[start, end)`, the script converts them explicitly to 1-based midpoints `(start + 1L + end) %/% 2L`. Pairwise all-vs-all alignments keep exact `map_match / map_length` nucleotide identity percentages and strand inversion orientation.

{{step:practice-virophage-microsynteny:inputs}}

## Layered genes, mobile elements, ribbons, and GC tracks {#layers}

On `coord_collinear(axis = "x")`, `geom_link_ribbon()` connects adjacent genomes with `scale_fill_identity_pct()`, while gold `geom_feature()` blocks highlight integrated Ngaro retrotransposons, black `geom_feature()` blocks mark terminal inverted repeats, and stranded `geom_gene()` arrows show major capsid, packaging ATPase, integrase, protease, and replication genes. Above each genome, a `50-bp` `geom_track_line()` reveals the characteristic GC shift across integrated Ngaro elements.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original `gggenomes` v1.2.0 MIT dataset; Hackl et al., *eLife* 2021).
- **Coordinate domain**: 1-based closed `bp` (with explicit 0-based half-open conversion on the GC window file).
- **Related guides**: [Collinear features](collinear-features.md), [Collinear tracks](collinear-tracks.md), and [Scale scope](scale-scope.md).

## Complete code and figure {#complete}

{{example:practice-virophage-microsynteny}}
