**Plotting in practice** collects complete, reproducible scientific figures drawn with ggchord from public sequence records, open-source package datasets, and published research studies. Each case documents its original source, coordinate unit and interval convention, data preparation steps, runnable R code, and reproduction level (`R1` original runnable input, `R2` same biological target with recomputed or updated public records, or `R3` design study or explicitly labelled simulated data).

## Real-world scientific cases {#scientific-cases}

These reproducible workflows translate real public datasets and canonical genomics figure designs into layered ggchord grammar:

- **Macrosynteny, genetic maps, PAF alignments, and population genetics**: [Three-species angiosperm macrosynteny](practice-ternary-synteny.md) (*Amborella*–grape–*Liriodendron*, `RIdeogram` / *Nature Plants* 2019), [Sunflower genetic linkage map comparison](practice-genetic-linkage-map.md) (continuous `cM`, `syntR` / *Mol Ecol Resour* 2020), [Liriodendron Fst and Pi multi-track landscape](practice-liriodendron-popgen.md), [Three-trait circular GWAS Manhattan plot](practice-gwas-manhattan.md) (Pig 60K, `rMVP`), and [Pairwise PAF dot plot, synteny, and coverage](practice-paf-multiview.md) (`pafr` / `D-GENIES` style).
- **Microsynteny, gene clusters, pan-genome PAV, organelles, and transcript/protein architecture**: [Six endogenous virophage genomes](practice-virophage-microsynteny.md) (`gggenomes` / *eLife* 2021), [Fungal burnettramic acid BGC comparison](practice-bgc-clusters.md) (`clinker` / *Bioinformatics* 2021), [Pan-genome three-state gene PAV matrix](practice-pangenome-pav.md) (`Present` / `Absent` / `NA`), [Human mitochondrial genome (rCRS)](practice-human-mtdna.md) (`NC_012920.1`), [Human SOD1 transcript isoforms and splice junctions](practice-transcript-isoforms.md) (`ggtranscript` / *Bioinformatics* 2022), [Human PKNOX1 piecewise intron compression](practice-intron-compression.md) (`interval_scale`), [Human CTCF binding motif and reverse-complement logo](practice-ctcf-motif.md) (`JASPAR MA0139.1`), [E. coli CRP signed binding energy logo](practice-signed-logo.md) (`Logomaker` / *PNAS* 2010), and [Human BRCA2 and PKA Pfam domain architectures](practice-protein-domains.md) (`InterPro` / `Pfam`).
- **Copy number, repeat matrices, and splicing arcs**: [Copy-number segments and BAF tracks](practice-cnv-segments.md) (`CNVkit` / `CNVpytor` style, `R3`), [Tandem and inverted repeat similarity matrix](practice-repeat-dotmatrix.md) (`ModDotPlot` / `StainedGlass` style, `R2`), and [Alternative exon skipping with directional splice arcs](practice-splice-sashimi.md) (`ggsashimi` style, `R3`).

## Flagship figures {#flagships}

These ten migrated flagship figures demonstrate ggchord across all seven coordinate systems (`coord_chord()`, `coord_collinear()`, `coord_spokes()`, `coord_sankey()`, `coord_circular()`, `coord_dotplot()`, and `coord_grid()`) and multi-panel `ggchord_fusion()` compositions. Each page carries the complete dataset summary, step-by-step layer construction, and standalone code.

{{case-gallery}}

## Plasmid map cases {#plasmid-maps}

Circular plasmid maps cover thirteen widely used bacterial, mammalian, plant, and CRISPR vectors—from compact cloning backbones such as `pSB1C3`, `pUC19`, and `pBR322` to dense multi-cassette expression plasmids such as `pETDuet-1`, `pTRIPZ`, and `pSpCas9(BB)-2A-GFP (PX458)`. Open the [plasmid map catalogue](plasmid-catalog.md) to compare all thirteen vectors side by side.

## Scientific workflow standards {#workflow-standards}

Every new case added to **Plotting in practice** follows four rules:

- **Traceable open inputs**: Original public accessions, package datasets, or publication tables are cited explicitly with their coordinate system (`bp`, `aa`, alignment column, or window coordinate) and licensing terms.
- **Separation of analysis and plotting**: ggchord consumes pre-computed alignments, intervals, signals, and annotations rather than running sequence aligners or statistical inference inside plotting layers.
- **Explicit reproduction grades**: Cases state clearly whether they reproduce an original input (`R1`), use updated or recomputed open records for the same biological target (`R2`), or adapt a visual design on synthetic teaching data (`R3`).
- **Independent execution**: Every figure can be regenerated directly from its standalone R script without manual post-editing.
