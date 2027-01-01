How do you plot signed biophysical binding energies (`-ΔΔG` in `kcal/mol`) where favourable bases rise above zero and unfavourable bases stack below zero—without forcing energy matrices into probability simplexes? This **R1** practice case reproduces the classic *Escherichia coli* CRP binding energy logo from `Logomaker` (MIT; Kinney et al., *PNAS* 2010, `107(20):9158–9163`) using `geom_logo(method = "weight")`.

{{figure:practice-signed-logo}}

## Source energy matrix and signed weight convention {#inputs}

The file `inst/extdata/practice/logomaker_crp_energy.txt` holds the original `26`-position *E. coli* CRP binding energy matrix (`kcal/mol`). Negating each entry yields binding affinity (`-ΔΔG`): positive weights indicate bases that stabilize CRP binding and stack upward from zero, whereas negative weights indicate destabilizing substitutions and stack downward below zero.

{{step:practice-signed-logo:inputs}}

## Signed glyph stacking and per-column energy span {#plot}

`geom_logo(aes(pos = column, letter = letter, weight = weight), data = crp_long, method = "weight", alphabet = "DNA")` stacks positive and negative glyphs independently on either side of a rendered `y = 0` baseline spanning all declared visible weight columns, revealing the palindromic `TGTGA ... TCACA` CRP half-sites cleanly. A companion `geom_track_col()` summarizes total energetic specificity (`max - min`, `kcal/mol`) across every column.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original `Logomaker` v0.8 MIT `crp_energy_matrix.txt`; Kinney et al., *PNAS* 2010).
- **Coordinate domain**: 1-based motif column indices `1..26` (converted from 0-based `pos` `0..25`).
- **Related guides**: [Sequence grids](grid-guide.md), [Grid logo and statistics](grid-logo-stats.md), and [Human CTCF motif logo](practice-ctcf-motif.md).

## Complete code and figure {#complete}

{{example:practice-signed-logo}}
