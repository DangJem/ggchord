How do you compare homologous biosynthetic gene clusters (`BGCs`) across multiple fungal species—colouring gene arrows by conserved protein family while shading cross-cluster ribbons by amino-acid sequence identity? This **R2** practice case reproduces the five-species burnettramic acid (`bua`) cluster comparison from `clinker` (MIT; Gilchrist & Chooi, *Bioinformatics* 2021, `37:2473–2475`; Li et al., *Organic Letters* 2019) using `geom_gene()`, `geom_link_ribbon()`, and independent `scale_for()` colour scales.

{{figure:practice-bgc-clusters}}

## Single-contig fungal BGC records and protein homology {#inputs}

The bundled tables `inst/extdata/practice/clinker_bua_clusters.tsv`, `clinker_bua_genes.tsv` (`42` CDS), and `clinker_bua_links.tsv` (`29` adjacent-cluster homologous links) are parsed directly from the five MIT GenBank records in `clinker/examples/` (*Aspergillus burnettii* `scaffold_377`, *A. alliaceus*, *A. mulundensis*, *A. versicolor*, and *Penicillium vexata*). Pairwise protein sequence identities cluster the core `buaA` PKS-NRPS and tailoring enzymes into nine homologous families.

{{step:practice-bgc-clusters:inputs}}

## Orientation-aligned gene arrows and identity ribbons {#plot}

`layout_sequences(orientation = c("A. burnettii" = -1, "P. vexata" = -1))` reverses the two inverted scaffolds for collinear reading around `buaA` without altering source coordinates. `geom_link_ribbon()` maps continuous amino-acid `identity_pct` to a neutral slate gradient while `geom_gene(position = position_offset(0), shape = "arrow_flush")` colours genes by homologous protein family, each governed by its own `scale_for()` scale.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R2` (original `clinker` MIT fungal GenBank records with recomputed pairwise amino-acid sequence identities; *A. burnettii* uses its primary `buaA` scaffold `scaffold_377`).
- **Coordinate domain**: 1-based closed genomic intervals (`domain_type = "cell"`, `22.1–27.6 kb` single-contig loci).
- **Related guides**: [Collinear synteny](collinear.md), [Six endogenous virophage genomes](practice-virophage-microsynteny.md), and [Scales and legends](scale-scope.md).

## Complete code and figure {#complete}

{{example:practice-bgc-clusters}}
