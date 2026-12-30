How do you verify a transcription factor binding profile against its exact reverse complement while pairing classical sequence logo letter stacks with numeric information-content bars? This **R1** practice case renders the `19-bp` human CTCF binding matrix (`MA0139.1`) from the open-access `JASPAR` database (CC-BY 4.0).

{{figure:practice-ctcf-motif}}

## Source matrix and reverse-complement derivation {#inputs}

The file `inst/extdata/practice/jaspar_MA0139.1_CTCF.jaspar` stores the raw four-row nucleotide count matrix (`A`, `C`, `G`, `T` across `19` columns). Normalizing each column yields canonical base frequencies (`frequency`), exact Shannon information content in bits (`2 + sum(p * log2(p))`), and the exact reverse-complement profile obtained by reversing column indices `19..1` and complementing `A <-> T` and `C <-> G`.

{{step:practice-ctcf-motif:inputs}}

## Paired forward and reverse-complement logo panels {#panels}

Each panel combines `geom_grid()` (consensus base row), `geom_logo(method = "bits")`, and a top `geom_track_col()` displaying exact per-column information content (`0–2 bits`). `ggchord_fusion()` stacks the forward (`5'->3'`) and reverse-complement (`3'->5'`) profiles with a collected information-content colour bar.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original `JASPAR` `MA0139.1` PFM, CC-BY 4.0; uniform 0.25 DNA background, zero small-sample correction).
- **Coordinate domain**: 1-based motif column indices `1..19`.
- **Related guides**: [Sequence grids](grid-guide.md), [Grid logo and statistics](grid-logo-stats.md), and [Fusion composition](fusion.md).

## Complete code and figure {#complete}

{{example:practice-ctcf-motif}}
