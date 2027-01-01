How do you display multiple eukaryotic transcript isoforms with thin UTR exons, thicker coding sequence (`CDS`) blocks, start/stop codon markers, and real RNA-seq splice junctions aligned to a shared genomic locus? This **R1** practice case draws all four Ensembl human `SOD1` isoforms and observed GTEx splice junctions from `ggtranscript` (MIT; Zhang et al., *Bioinformatics* 2022, `38:4844–4845`) using layered `geom_feature()`, `geom_site()`, and `geom_link_line()` primitives.

{{figure:practice-transcript-isoforms}}

## Locus-relative coordinates and element separation {#inputs}

The bundled tables `inst/extdata/practice/ggtranscript_sod1_annotation.tsv` (`43` rows) and `inst/extdata/practice/ggtranscript_sod1_junctions.tsv` (`5` GTEx junctions) span `chr21:31,659,666–31,668,931` (`9,266 bp`, `+` strand). Shifting coordinates into `1..9266` while formatting `scale_seq_continuous()` back to genomic megabases preserves exact exon, `CDS`, codon, and junction alignment across all four transcript rows (`SOD1-201` through `SOD1-204`).

{{step:practice-transcript-isoforms:inputs}}

## Layered UTR/CDS thickness and splice arcs {#plot}

Each isoform row uses `geom_seq(shape = "line")` as its intronic backbone. Two overlaid `geom_feature()` layers draw thin UTR/non-coding exons (`thickness = 2.6`) beneath thicker coding `CDS` blocks (`thickness = 5.2`), `geom_site(shape = "lollipop")` marks translation start and stop codons, and `geom_link_line(side = "positive", arc_scale = "sqrt")` scales GTEx junction arcs by `mean_count`.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original `ggtranscript` v1.0.0 MIT `sod1_annotation` and `sod1_junctions`; Zhang et al. 2022).
- **Coordinate domain**: 1-based closed genomic intervals (`domain_type = "cell"`, `9,266 bp` span on human `chr21`).
- **Related guides**: [Collinear synteny](collinear.md), [Alternative exon skipping with directional splice arcs](practice-splice-sashimi.md), and [Human BRCA2 and PKA Pfam domain architectures](practice-protein-domains.md).

## Complete code and figure {#complete}

{{example:practice-transcript-isoforms}}
