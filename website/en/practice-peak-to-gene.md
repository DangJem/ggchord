How do you connect distal enhancer peaks in an upper epigenomic signal track directly to their target gene promoters below—and draw peak-to-peak chromatin hub arches across unequal peak heights—without hardcoding brittle pixel offsets? This **R2** practice case uses `geom_link_line(layer = ..., layer2 = ..., anchor = ..., anchor2 = ...)` on the real GRCh38 human β-globin (`HBB`) Locus Control Region (`chr11:5.224-5.303 Mb`) using NCBI RefSeq curated genes and ENCODE Phase 3 cCRE and DNase-seq clusters.

{{figure:practice-peak-to-gene}}

## Real GRCh38 β-globin locus and ENCODE regulatory peaks {#inputs}

The `79 kb` locus (`chr11:5,224,001-5,303,000`) combines `8` curated RefSeq genes (`HBB`, `HBD`, `HBBP1`, `BGLT3`, `HBG1`, `HBG2`, `HBE1`, `OR51B4`), `30` ENCODE Phase 3 SCREEN candidate cis-regulatory elements (`cCREs`, including the five Locus Control Region hypersensitive sites `HS1`-`HS5` with `z_score = 5.95-7.80`), and `70` ENCODE DNase-seq hypersensitive clusters.

{{step:practice-peak-to-gene:inputs}}

## Layer-element geometric anchoring (`layer` / `layer2`) {#plot}

Instead of guessing manual backbone offsets that break whenever track thickness, gap, or gene lane placement changes, `geom_link_line()` binds endpoints directly to laid-out layer geometry:

- **Enhancer-to-gene loops**: `layer = "ccre_stems", layer2 = "hbb_genes", anchor = "negative", anchor2 = "positive"` anchors each curved arrow from the exact lower base of its ENCODE cCRE stem straight onto the upper transcription start edge of its target globin gene (`aes(feature_id2 = feature_id2)` disambiguating the target gene at the specified source position; conflicting identifiers and positions raise an error).
- **Intra-LCR peak-to-peak arches**: `layer = "ccre_peaks", layer2 = "ccre_peaks", anchor = "positive"` launches dashed arches directly from each laid-out `HS1`-`HS5` peak summit, clearing unequal peak heights automatically.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R2` (real GRCh38 coordinates and scores from NCBI RefSeq `ncbiRefSeqCurated` [Public Domain] and ENCODE Phase 3 `encodeCcreCombined` / `wgEncodeRegDnaseClustered` [CC-BY-4.0], paired with canonical 3C/Capture-C active chromatin hub loops from Carter et al. 2002 and Palstra et al. 2003).
- **Coordinate domain**: 1-based closed genomic intervals (`domain_type = "cell"`, `79,000 bp` window starting at GRCh38 `chr11:5,224,001`).
- **Related guides**: [Collinear tracks](collinear-tracks.md), [Transcript isoforms and splice junctions](practice-transcript-isoforms.md), and [Scales and legends](scale-scope.md).

## Complete code and figure {#complete}

{{example:practice-peak-to-gene}}
