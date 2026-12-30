How do you trace ancient whole-genome triplication across three angiosperm lineages (*Amborella trichopoda*, *Vitis vinifera*, and *Liriodendron chinense*) without losing inverted block orientation or switching data formats between linear and circular views? This **R1** practice case reproduces the three-species macrosynteny comparison from `RIdeogram` (Artistic-2.0), derived from Chen et al. (*Nature Plants* 2019, DOI `10.1038/s41477-018-0323-6`).

{{figure:practice-ternary-synteny}}

## Source data and coordinate contract {#inputs}

The bundled files `inst/extdata/practice/rideogram_ternary_karyotype.tsv.gz` and `rideogram_ternary_synteny.tsv.gz` preserve the original 138 chromosomes/scaffolds (`100` *Amborella* scaffolds, `19` grape chromosomes, `19` *Liriodendron* chromosomes) and all `590` syntenic blocks in `bp` coordinates. Two data-preparation checks are essential:

- **Swapped coordinate columns**: `RIdeogram`'s `synteny_ternary_comparison` stores `Species_1` intervals in `Start_2`/`End_2` and `Species_2` intervals in `Start_1`/`End_1`. Reversing that mapping would push coordinates past the reference chromosome lengths.
- **Preserved inversions**: Blocks with `Start > End` (`225` on the query side, `101` on the subject side) are normalized to ascending 1-based closed `[start, end]` intervals while keeping their exact orientation in `strand` and `strand2`.

{{step:practice-ternary-synteny:inputs}}

## Linear three-tier and circular chord views {#views}

The left panel groups chromosomes by species (`seq_groups("species")`) on `coord_collinear(axis = "x", align = "center")`, placing muted background ribbons underneath the `11` highlighted red blocks tracing the conserved ancestral cluster (`Amb_scf7` to grape chromosomes `6`/`8`/`13` and *Liriodendron* chromosomes `10`/`14`). The right panel projects the exact same normalized tables onto `coord_chord()`, revealing all three pairwise comparisons simultaneously.

{{snippet:practice-ternary-synteny:linear}}

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original runnable `RIdeogram` v0.2.2 example tables, Artistic-2.0; biological source Chen et al., *Nature Plants* 2019).
- **Coordinate domain**: 1-based closed `bp`; only scaffolds participating in the `590` syntenic blocks are displayed, retaining their complete reference lengths.
- **Related guides**: [Collinear plots](collinear.md), [Chord diagrams](chord.md), and [Fusion composition](fusion.md).

## Complete code and figure {#complete}

{{example:practice-ternary-synteny}}
