**Plotting in practice** collects complete, reproducible scientific figures drawn with ggchord from public sequence records, open-source package datasets, and published research studies. Each case documents its original source, coordinate unit and interval convention, data preparation steps, runnable R code, and reproduction level (`R1` original runnable input, `R2` same biological target with recomputed or updated public records, or `R3` design study or explicitly labelled simulated data).

## Real-world scientific cases {#scientific-cases}

These twenty-three reproducible workflows translate real public datasets and canonical genomics figure designs into layered ggchord grammar across five thematic areas:

- **Synteny, rearrangements, and genetic maps**: [Three-species angiosperm macrosynteny](practice-ternary-synteny.md) (*Amborella*–grape–*Liriodendron*, `RIdeogram` / *Nature Plants* 2019), [Multi-scale structural variation Fusion](practice-sv-rearrangement.md) (genome-wide SV overview + `fusion_magnify_manual()` breakpoint zoom), [Sunflower genetic linkage map comparison](practice-genetic-linkage-map.md) (continuous `cM`, `syntR` / *Mol Ecol Resour* 2020), and [Pairwise PAF dot plot, synteny, and coverage](practice-paf-multiview.md) (`pafr` / `D-GENIES` style).
- **Gene clusters, pan-genomes, and organelles**: [Six endogenous virophage genomes](practice-virophage-microsynteny.md) (`gggenomes` / *eLife* 2021), [Fungal burnettramic acid BGC comparison](practice-bgc-clusters.md) (`clinker` / *Bioinformatics* 2021), [Pan-genome three-state gene PAV matrix](practice-pangenome-pav.md) (`Present` / `Absent` / `NA`), [Arabidopsis chloroplast circular genome](practice-arabidopsis-chloroplast.md) (quadripartite `NC_000932.1`, GC% & GC skew, `IRb`-`IRa` ribbon), and [Human mitochondrial genome (rCRS)](practice-human-mtdna.md) (`NC_012920.1`).
- **Chromosomes, GWAS, and quantitative tracks**: [Human GRCh38 chromosome ideograms](practice-human-ideogram.md) (UCSC `cytoBandIdeo` Giemsa bands, opposing triangle centromeres, and landmark lollipops), [Liriodendron Fst and Pi multi-track landscape](practice-liriodendron-popgen.md), [Three-trait circular GWAS Manhattan plot](practice-gwas-manhattan.md) (Pig 60K, `rMVP`), and [Copy-number segments and BAF tracks](practice-cnv-segments.md) (`CNVkit` / `CNVpytor` style, `R3`).
- **Transcripts, epigenomics, and multi-panel Fusion**: [Human SOD1 transcript isoforms and splice junctions](practice-transcript-isoforms.md) (`ggtranscript` / *Bioinformatics* 2022), [Human PKNOX1 piecewise intron compression](practice-intron-compression.md) (`interval_scale`), [Alternative exon skipping with directional splice arcs](practice-splice-sashimi.md) (`ggsashimi` style, `R3`), [Enhancer peak-to-gene regulatory anchoring](practice-peak-to-gene.md) (GRCh38 `HBB` LCR ENCODE cCREs & DNase + `geom_link_line(layer, layer2)`), and [Phylogeny, cluster synteny, and heatmap Fusion](practice-phylo-cluster-fusion.md) (`layout_fusion_grid(align_rows = ...)`).
- **Repeats, alignments, protein domains, and logos**: [Tandem and inverted repeat similarity matrix](practice-repeat-dotmatrix.md) (`ModDotPlot` / `StainedGlass` style, `geom_dotplot_rect()`, `R2`), [RNA alignment and base-pairing arcs](practice-rna-msa-arcs.md) (Rfam `RF00005` tRNA seed MSA + `21` nested `SS_cons` cloverleaf arcs), [Human BRCA2 and PKA Pfam domain architectures](practice-protein-domains.md) (native `aa` coordinates), [Human CTCF binding motif and reverse-complement logo](practice-ctcf-motif.md) (`JASPAR MA0139.1`), and [E. coli CRP signed binding energy logo](practice-signed-logo.md) (`Logomaker` / *PNAS* 2010, `geom_logo(method = "weight")`).

## Flagship figures {#flagships}

These ten migrated flagship figures demonstrate ggchord across all seven coordinate systems (`coord_chord()`, `coord_collinear()`, `coord_spokes()`, `coord_sankey()`, `coord_circular()`, `coord_dotplot()`, and `coord_grid()`) and multi-panel `ggchord_fusion()` compositions. Each page carries the complete dataset summary, step-by-step layer construction, and standalone code.

{{case-gallery}}

## Plasmid map cases {#plasmid-maps}

Circular plasmid maps cover thirteen widely used bacterial, mammalian, plant, and CRISPR vectors—from compact cloning backbones such as `pSB1C3`, `pUC19`, and `pBR322` to dense multi-cassette expression plasmids such as `pETDuet-1`, `pTRIPZ`, and `pSpCas9(BB)-2A-GFP (PX458)`. Open the [plasmid map catalogue](plasmid-catalog.md) to compare all thirteen vectors side by side.

## Scientific workflow standards {#workflow-standards}

Every new case added to **Plotting in practice** follows four rules:

- **Traceable open inputs**: Original public accessions, package datasets, or publication tables are cited explicitly with their coordinate system (`bp`, `aa`, `cM`, alignment column, or window coordinate) and licensing terms.
- **Separation of analysis and plotting**: ggchord consumes pre-computed alignments, intervals, signals, and annotations rather than running sequence aligners or statistical inference inside plotting layers.
- **Explicit reproduction grades**: Cases state clearly whether they reproduce an original input (`R1`), use updated or recomputed open records for the same biological target (`R2`), or adapt a visual design on synthetic teaching data (`R3`).
- **Independent execution**: Every figure can be regenerated directly from its standalone R script without manual post-editing.
