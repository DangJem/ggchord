How do you visualize a `59.4 kb` eukaryotic gene whose coding exons are `60–150 bp` wide and buried inside `10–25 kb` introns—without cutting the backbone into disconnected pieces or faking genomic coordinates? This **R1** practice case compares six Ensembl human `PKNOX1` isoforms from `ggtranscript` (MIT; Zhang et al., *Bioinformatics* 2022) at true genomic scale versus piecewise intron-compressed scale using `layout_sequences(interval_scale = ...)`.

{{figure:practice-intron-compression}}

## Deriving shared intronic intervals {#inputs}

The bundled table `inst/extdata/practice/ggtranscript_pknox1_annotation.tsv` (`112` rows on `chr21:42,974,510–43,033,931`) spans `59,422 bp`. Merging all exon intervals across the six displayed isoforms identifies every purely intronic gap wider than `400 bp` where no isoform has an exon. Assigning `scale = 0.05` compresses those shared introns twenty-fold while preserving full `1.0x` display scale across every coding exon, UTR, NMD exon, and retained intron.

{{step:practice-intron-compression:inputs}}

## Synchronized piecewise projection and truthful axes {#plot}

Panel A shows the unmodified linear coordinate system, where long introns consume over `85%` of the panel width. Panel B applies `layout_sequences(interval_scale = shared_introns)` on `coord_collinear()` and marks the compressed intronic spans with pale amber `geom_seq_region()` bands. Every backbone, exon, `CDS`, label, and `scale_seq_continuous()` megabase tick shares the exact monotonic piecewise transform so readers always see real genomic positions.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original `ggtranscript` v1.0.0 MIT `pknox1_annotation`; Zhang et al. 2022).
- **Coordinate domain**: 1-based closed genomic intervals (`domain_type = "cell"`, `59,422 bp` locus on human `chr21`) with piecewise linear display transform (`scale = 0.05` on shared introns `> 400 bp`).
- **Related guides**: [Collinear synteny](collinear.md), [Human SOD1 transcript isoforms and splice junctions](practice-transcript-isoforms.md), and [Fusion layouts](fusion.md).

## Complete code and figure {#complete}

{{example:practice-intron-compression}}
