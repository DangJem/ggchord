<!-- Generated from website/readme-template.md and website/readme-text.json. -->
<p align="center">
  <img src="man/figures/logo.png" alt="ggchord" width="280">
</p>

🌐 **Switch language** · [English](README.md) · [现代汉语](README-Hans.md)

# ggchord

Draw sequence comparisons in R and follow a region from a whole genome down to its letters. ggchord places genes, alignment ribbons and quantitative tracks on sequence coordinates. You can follow the same interval in a chord diagram, on parallel rows or in a magnified detail.

> [!IMPORTANT]
> This checkout continues development on **v0.50.0-beta.2**, toward v0.50.0. `v0.50.0-beta.2` is the development label; R reports `0.49.9002` because the `Version` field in `DESCRIPTION` uses numeric components. That number sorts before `0.50.0` and does not identify an exact source revision. The v0.50.0 redesign is incompatible with v0.29.0 and earlier and does not provide compatibility wrappers or a deprecation period. If your scripts use the old API, pin the GitHub release **v0.29.0**. Use the documentation and example code from the same checkout as the package source.

[Draw a first plot](#quick-start) · [Development tutorial](vignettes/ggchord_vignette.Rmd) · [Published website (separate snapshot)](https://dangjem.github.io/ggchord/)

<a id="modules"></a>
## Four plotting modules

| Module | Use it to | Views |
| --- | --- | --- |
| [I · Multi-sequence relationships](#multi-sequence) | Compare matched intervals and the order of genes across references. | Chord · Collinear · Spokes · Sankey |
| [II · Single-sequence circular maps](#single-sequence) | Locate genes, primers and cuts around a single molecule. | Circular |
| [III · Alignment dot plots](#alignment) | Read the position and direction of each local match on query and subject axes. | Dotplot |
| [IV · Multi-view composition](#composition) | Connect an overview to a detail by its sequence and interval. | Fusion |

<a id="examples"></a>
## Real-data figures

<a id="multi-sequence"></a>
### I · Multi-sequence relationships

<table>
  <tr>
    <td width="50%"><strong>Chord · relationships across four genomes</strong><br><a href="man/figures/readme/showcasechord.png"><img src="man/figures/readme/showcasechord.png" alt="Four-genome Chord flagship with labelled genes and alignment ribbons" width="460"></a><br>Compare four genome references with strand-aware gene arrows and ribbons coloured by reported alignment identity.</td>
    <td width="50%"><strong>Collinear · order, orientation and cross-row links</strong><br><a href="man/figures/readme/showcasecollinear.png"><img src="man/figures/readme/showcasecollinear.png" alt="Four-genome Collinear flagship with strand-separated genes and cross-row ribbons" width="460"></a><br>Parallel rows share a base-pair scale. Trace a ribbon from one row to the next to compare the order of matching regions.</td>
  </tr>
</table>

<table>
  <tr>
    <td width="50%"><strong>Spokes · synteny along radiating axes</strong><br><a href="man/figures/readme/flagradial.png"><img src="man/figures/readme/flagradial.png" alt="Spokes flagship derived from the four-genome Chord example" width="460"></a><br>Each spoke carries one reference. Follow a ribbon between spokes to locate the corresponding intervals.</td>
    <td width="50%"><strong>Sankey · source intervals across two mirrored columns</strong><br><a href="man/figures/readme/flagsankey.png"><img src="man/figures/readme/flagsankey.png" alt="Sankey flagship derived from the four-genome Collinear example" width="460"></a><br>Each reference appears once in the query column and once in the subject column. Ribbon colour shows the percentage of identical letters in the alignment.</td>
  </tr>
</table>

<a id="single-sequence"></a>
### II · Single-sequence circular maps

<a href="man/figures/readme/completeduet.png"><img src="man/figures/readme/completeduet.png" alt="pETDuet-1 circular map with features, primers and cut-site labels" width="460"></a>

The pETDuet-1 map draws genes, primer arrows and restriction-site labels around one reference. The figure uses 58 enzyme observations and groups labels that share a cut boundary.

<a id="alignment"></a>
### III · Alignment dot plots

<a href="man/figures/readme/flagdotplot.png"><img src="man/figures/readme/flagdotplot.png" alt="Four-by-four matrix of exact word matches and observed alignments for the same four sequences" width="460"></a>

The 16 comparisons between four references count all 952,368 forward nine-letter word-start pairs in 1 kb × 1 kb bins. Darker blue-green points mark denser bins. For the 78 reported local alignments, the stepped colour scale shows percent identity and line width shows length.

<a id="composition"></a>
### IV · Multi-view composition

<a href="man/figures/readme/flagfusion.png"><img src="man/figures/readme/flagfusion.png" alt="Six panels show genome comparisons, a local window and the first 60 bases of a nearby CDS" width="460"></a>

Compare the chord view (A), horizontal Sankey (B) and spokes view (C). On the four-row collinear overview (D), follow the selected positions to the local gene context (E), then to the first 60 bases of a CDS on OQ646790.1 (F, 11,006–11,065 bp).

[Input files](examples/) · [Figure source](tools/make-readme-plots.R) · [Data preparation](data-raw/) · [Data sources and attribution](website/ASSET-SOURCES.md)

<a id="get-started"></a>
## Get started

<a id="installation"></a>
### Installation

Use the same source revision as this README. On GitHub, open the commit you want to reproduce and download its source archive. Unpack it and start R in the directory containing `DESCRIPTION`. For a local checkout, start R in that same directory.

```r
install.packages("remotes")
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
```

Check the version in a fresh session with `packageVersion("ggchord")`. For a published version, see [GitHub releases](https://github.com/DangJem/ggchord/releases).

<a id="quick-start"></a>
### Draw a first plot

Sequence A is 100 bp long and B is 80 bp long. The first table gives their lengths. The single row in the second table says that positions 20–40 on A match positions 30–50 on B.

```r
library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 40, seq_id2 = "B", start2 = 30, end2 = 50)

comparison <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit
  ) +
  geom_seq_label(aes(label = seq_id)) +
  coord_chord()
comparison
```

<a href="man/figures/readme/readme-first-plot.png"><img src="man/figures/readme/readme-first-plot.png" alt="Arrows labelled A and B form two arcs. One ribbon joins positions 20–40 on A to 30–50 on B." width="540"></a>

Follow the ribbon to the scale on each arrow. To see the same intervals on parallel rows, replace `coord_chord()` in the example with `coord_collinear()`.

<a id="output"></a>
### Preview and save

The preview below uses the same size as the image above. Save at those dimensions to give the labels the same space in the exported figure.

```r
view_ggchord(comparison, width = 7, height = 5, units = "in")
library(ggplot2)
ggsave("ggchord.png", comparison, width = 7, height = 5, units = "in", dpi = 144)
```

<a id="design-inspiration"></a>
## Design inspiration

**From tables to layers.** ggchord adopts the layered grammar of [ggplot2](https://ggplot2.tidyverse.org/). A sequence table supplies the rulers, an observation table supplies the marks, and a coordinate system places them on the page. Fields for the two ends of a match use the query and subject vocabulary of [BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/). The multi-table design of [gggenomes](https://thackl.github.io/gggenomes/) informed how sequences, features and links stay associated when a region is selected or reversed.

**Whole genomes and gene order.** [Circos](https://circos.ca/) showed how sectors and ribbons can make relationships visible around a circle. The project compared [circlize](https://jokergoo.github.io/circlize_book/book/) for concentric track layouts and [trackViewer](https://bioconductor.org/packages/trackViewer/) for quantitative tracks. In linear views, [clinker](https://github.com/gamcil/clinker) illustrated how arrows and links reveal conserved gene order. [gggenes](https://wilkox.org/gggenes/) and [genoPlotR](https://genoplotr.r-forge.r-project.org/) provided comparisons for arrow direction, aligned regions and genomic scales.

**Labels that remain legible.** [DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer) informed the early placement of annotations. Later work compared the circular label layout of [CGView.js](https://js.cgview.ca/) and the way [ggrepel](https://ggrepel.slowkow.com/reference/geom_text_repel.html) accounts for text dimensions. The [ggview](https://github.com/idmn/ggview) workflow informed previews at the intended export size.

**From overview to detail.** Early Fusion designs considered the named panel areas and shared guides of [patchwork](https://patchwork.data-imaginist.com/articles/guides/layout.html) and the alignment of adjacent plots in [aplot](https://yulab-smu.top/aplot/). [ggmagnify](https://hughjonesd.github.io/ggmagnify/) provided a visual reference for indicating which region an inset enlarges. Fusion locates the ends of each connector using the panel, sequence and source interval.

**Reading individual letters.** The compact alignment grid draws on [ggmsa](https://bioconductor.org/packages/ggmsa/). The nucleotide and amino-acid chemistry palettes adapt some of its colour values, with [attribution in the package notice](inst/NOTICE). The design review considered [ggseqalign](https://bioconductor.org/packages/ggseqalign/) for pairwise displays and [ggseqlogo](https://omarwagih.github.io/ggseqlogo/) for column summaries. It also listed [Jalview](https://www.jalview.org/) and [ESPript](https://espript.ibcp.fr/ESPript/ESPript/) as further references for annotated alignments.

[Report an issue](https://github.com/DangJem/ggchord/issues) · [MIT license](inst/licenses/LICENSE.md)
