How do you compare multi-domain protein architectures directly in native amino-acid (`aa`) coordinates alongside member-library match confidence? This **R1** practice case reads real UniProt / InterPro Pfam signatures for human **BRCA2** (`P51587`, `3,418 aa`) and **PKA catalytic subunit alpha** (`P00517`, `351 aa`) bundled under CC0-1.0 in `inst/extdata/`.

{{figure:practice-protein-domains}}

## Source signatures in native `aa` coordinates {#inputs}

`read_signature_matches()` imports `P51587-signatures.tsv` (`13` Pfam matches: seven `PF00634` BRC repeats, helical, `OB1`, Tower, `OB2`, `OB3`, and `TR2`) and `P00517-signatures.tsv` (protein kinase domain) directly into `domain_type = "cell"` interval tables without converting amino-acid coordinates to nucleotide coordinates. Each domain's Pfam E-value (`source_score`) is transformed to `-log10(E)` for the companion confidence track.

{{step:practice-protein-domains:inputs}}

## Domain blocks and confidence track {#plot}

`geom_feature(shape = "block", position = position_offset(0))` draws domain rectangles directly along each polypeptide backbone on `coord_collinear(axis = "x", fit = "labels")`, paired with automatically placed `geom_feature_label()` callouts and an upper `geom_track_col()` bar track showing `-log10(E)` for each domain hit.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original cached InterPro/Pfam signatures for UniProt `P51587` and `P00517`, CC0-1.0; see `inst/extdata/signature-sources.json`).
- **Coordinate domain**: Native 1-based closed amino-acid (`aa`) coordinates.
- **Related guides**: [Collinear features](collinear-features.md), [Feature shapes](feature-shapes.md), and [Sequence biology](sequence-biology.md).

## Complete code and figure {#complete}

{{example:practice-protein-domains}}
