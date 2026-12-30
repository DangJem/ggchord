How do you combine a real RNA multiple sequence alignment, information-content bits logo, consensus sequence, column conservation bar track, and nested Watson–Crick secondary-structure base-pairing arcs inside one alignment grid? This **R1** practice case renders eight representative tRNAs (`77` columns) and all `21` canonical cloverleaf base pairs directly from the Rfam `RF00005` seed alignment (CC0 Public Domain).

{{figure:practice-rna-msa-arcs}}

## Rfam `RF00005` tRNA alignment and `SS_cons` base pairs {#inputs}

`read_aligned_fasta()` loads the eight aligned tRNA sequences (`AB003409.1` through `Z36079.1`, retaining all `77` non-empty alignment columns including variable-loop gaps), while the `21` balanced base pairs parsed from Rfam's `SS_cons` WUSS annotation partition cleanly into the four canonical cloverleaf stems: `Acceptor stem` (`7` pairs), `D-stem` (`4` pairs), `Anticodon stem` (`5` pairs), and `T-arm stem` (`5` pairs).

{{step:practice-rna-msa-arcs:inputs}}

## Nested secondary-structure arcs, bits logo, and conservation track {#plot}

Inside `coord_grid()`, `geom_grid(alphabet = "RNA", alpha = 0.32)` and `scale_fill_residue("RNA")` keep the residue cells softly tinted while letting `geom_logo(method = "bits")` pop with vivid nucleotide contrast across invariant tRNA landmarks (`U8`, `A14`, `G18`-`G19`, `U33`, `G53`-`C56`). `geom_link_line(route = "arc", coord_space = "column", side = "positive")` draws all `21` nested cloverleaf pairing arcs above the top alignment row, paired with `geom_consensus()` and a bottom `geom_track_col()` Shannon conservation track.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (aligned tRNA sequences and `SS_cons` secondary structure extracted directly from Rfam `RF00005` seed alignment [CC0-1.0 Public Domain]; Kalvari et al. 2021 *Nucleic Acids Research* 49:D192-D200).
- **Coordinate domain**: 1-based alignment column coordinates (`coord_space = "column"`, `77` columns) paired with per-sequence ungapped source positions.
- **Related guides**: [Alignment grids](grid-guide.md), [Grid annotations](grid-annotations.md), and [Human CTCF binding motif and reverse-complement logo](practice-ctcf-motif.md).

## Complete code and figure {#complete}

{{example:practice-rna-msa-arcs}}
