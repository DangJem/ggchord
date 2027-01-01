How do you display a positional three-state pan-genome gene presence–absence (`PAV`) matrix—explicitly distinguishing `Present`, `Absent` (true gene loss), and `NA` (unassembled / off-scaffold) directly aligned beneath a reference gene cluster? This **R2** practice case uses `geom_track_rect()` and `geom_track_col()` to project real homologous occupancy from the five fungal `bua` clusters (`clinker` MIT; Gilchrist & Chooi 2021) onto the complete *Aspergillus alliaceus* reference locus.

{{figure:practice-pangenome-pav}}

## Three-state PAV semantics (`Present`, `Absent`, `NA`) {#inputs}

Using the complete `27,584 bp` *A. alliaceus* locus (`9` conserved gene families) as the reference coordinate frame, each species row records whether a homolog is detected (`Present`), genuinely absent inside a complete single-contig cluster (`Absent` for `Ank` in *A. versicolor* and `Ank`/`buaB` in *P. vexata*), or unobserved because the assembly scaffold terminates (`NA` for the four leftmost genes beyond *A. burnettii* `scaffold_377`).

{{step:practice-pangenome-pav:inputs}}

## Multi-row positional matrix track and occupancy summary {#plot}

`geom_gene()` draws the reference cluster with `geom_gene_label()` annotations, `geom_track_col()` summarizes species occupancy (`2` to `5`) above the backbone, and a single `geom_track_rect()` layer below the backbone renders all five species rows at exact genomic `[start, end]` intervals with discrete `scale_fill_manual(..., na.value = "#CBD5E1")`—distinguishing true biological absence from missing assembly coverage without inventing synthetic zeros.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R2` (derived from the five MIT fungal GenBank records in `clinker/examples/` with explicit three-state `Present` / `Absent` / `NA` provenance).
- **Coordinate domain**: 1-based closed genomic intervals (`domain_type = "cell"`, `27,584 bp` *A. alliaceus* `NW_022474703` reference).
- **Related guides**: [Fungal burnettramic acid BGC comparison](practice-bgc-clusters.md), [Collinear tracks](collinear-tracks.md), and [Scales and legends](scale-scope.md).

## Complete code and figure {#complete}

{{example:practice-pangenome-pav}}
