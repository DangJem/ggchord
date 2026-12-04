<!-- Generated from website/readme-template.md and website/readme-text.json. -->
<p align="center">
  <img src="man/figures/logo.png" alt="ggchord" width="280">
</p>

[English](README.md) · [现代汉语](README-Hans.md)

# ggchord: sequences, annotations and relationships

Use ggchord to follow the same genomic interval from one view to another. In R you can compare sequences, label genes on a circular map, inspect local alignments or connect an overview to its sequence letters.

> [!IMPORTANT]
> This README describes the in-development v0.50.0 source. Install from this checkout to run its examples.

[Website](https://dangjem.github.io/ggchord/) · [Tutorial](vignettes/ggchord_vignette.Rmd) · [Report an issue](https://github.com/DangJem/ggchord/issues)

<a id="modules"></a>
## Four plotting modules

| Module | Use it to | Views |
| --- | --- | --- |
| I · Multi-sequence relationships | Compare sequence intervals, gene order and observed relationships. | Chord · Collinear · Radial · Sankey |
| II · Single-sequence circular maps | Draw intervals, sites and cuts on one sequence and label them with fixed or repelling placement. | Circular |
| III · HSP Dotplot | Inspect alignment intervals on query and subject axes. | Dotplot |
| IV · Multi-view composition | Connect independent plots through explicit source intervals. | Fusion |

The four multi-sequence coordinates arrange the same sequence intervals differently. Circular maps use one reference, and a dotplot uses a query and a subject axis. Fusion places independently constructed panels on one page. A table of aligned letters starts its own square-cell panel with `ggchord(cells)`.

<a id="examples"></a>
## Real-data figures

### I · Multi-sequence relationships

<table>
  <tr>
    <td width="50%"><strong>Chord · relationships across four genomes</strong><br><a href="man/figures/showcasechord.png"><img src="man/figures/showcasechord.png" alt="Four-genome Chord flagship with labelled genes and alignment ribbons" width="460"></a><br>Compare four genome references with strand-aware gene arrows and ribbons coloured by reported alignment identity.<br><a href="examples/make_readme_plots.R">Complete example →</a></td>
    <td width="50%"><strong>Collinear · order, orientation and cross-row links</strong><br><a href="man/figures/showcasecollinear.png"><img src="man/figures/showcasecollinear.png" alt="Four-genome Collinear flagship with strand-separated genes and cross-row ribbons" width="460"></a><br>The same source intervals share a base-pair scale. The declared display orientation orders each strand along its reference.<br><a href="examples/make_readme_plots.R">Complete example →</a></td>
  </tr>
</table>

<table>
  <tr>
    <td width="50%"><strong>Radial · synteny along radial spokes</strong><br><a href="man/figures/flagradial.png"><img src="man/figures/flagradial.png" alt="Radial flagship derived from the four-genome Chord example" width="460"></a><br>The same observations project onto radial spokes, preserving the reference identities and source interval endpoints.<br><a href="examples/make_readme_plots.R">Complete example →</a></td>
    <td width="50%"><strong>Sankey · source intervals across two mirrored columns</strong><br><a href="man/figures/flagsankey.png"><img src="man/figures/flagsankey.png" alt="Sankey flagship derived from the four-genome Collinear example" width="460"></a><br>Each source reference has a query and subject copy. Colours retain the same identity scale as the other comparison views.<br><a href="examples/make_readme_plots.R">Complete example →</a></td>
  </tr>
</table>

### II · Single-sequence circular maps

<a href="man/figures/showcaseplasmid.png"><img src="man/figures/showcaseplasmid.png" alt="pETDuet-1 circular map with features, primers and cut-site labels" width="460"></a>

The dense pETDuet-1 map shows features and primers inside the backbone, with labelled cut positions around the perimeter.

[Complete example](examples/make_readme_plots.R)

### III · HSP Dotplot

<a href="man/figures/flagdotplot.png"><img src="man/figures/flagdotplot.png" alt="Four-by-four matrix of observed local alignments between the four reference sequences" width="460"></a>

Every query is compared with all four subjects, including itself. A segment represents one reported local alignment. Colour encodes percent identity and line width encodes alignment length.

[Complete example](examples/make_readme_plots.R)

### IV · Multi-view composition

<a href="man/figures/flagfusion.png"><img src="man/figures/flagfusion.png" alt="Six panels show genome comparisons, a local window and the first 60 bases of a nearby CDS" width="460"></a>

Compare the chord view (A), horizontal Sankey (B) and radial view (C). On the four-row collinear overview (D), follow the selected positions to the local gene context (E), then to the first 60 bases of a CDS on OQ646790.1 (F, 11,006–11,065 bp).

[Complete example](examples/make_readme_plots.R)

The gallery uses the following inputs, figure scripts and source records.
[Input files](examples/) · [Figure source](examples/make_readme_plots.R) · [Data preparation](data-raw/) · [Data sources and attribution](website/ASSET-SOURCES.md)

<a id="get-started"></a>
## Get started

<a id="installation"></a>
### Installation

R ≥ 4.1.0 · ggplot2 ≥ 4.0.0

Install the stable release from [CRAN](https://CRAN.R-project.org/package=ggchord):

```r
install.packages("ggchord")
```

From the root of this checkout, install the development source.

```r
install.packages("remotes")
remotes::install_local(".", dependencies = NA)
```

The first figure uses only ggchord and data entered below. The script for reproducing the gallery also uses dplyr.

<a id="quick-start"></a>
### Draw a first plot

Sequence A is 100 bp long and B is 80 bp long. Draw one ribbon from bases 20–40 on A to bases 30–50 on B.

```r
library(ggchord)

seqs <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40,
                  saccver = "B", sstart = 30, send = 50)

p <- ggchord(seqs) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit) +
  geom_seq_label()

p
```

Follow the ribbon to the scale on each arrow. To compare the same intervals on parallel rows, run `p + coord_collinear()`.

<a id="output"></a>
### Preview and save

Preview and save at the same explicit dimensions so labels are arranged for the intended figure size.

```r
view_ggchord(p, width = 10, height = 8, units = "in")
ggplot2::ggsave("ggchord.png", p, width = 10, height = 8, units = "in", dpi = 144)
```

<a id="design-inspiration"></a>
## Design inspiration

**From tables to layers.** ggchord builds on the layered grammar of ggplot2. A sequence table supplies the reference, an observation table supplies a layer, and a coordinate system determines where that layer appears. BLAST supplied the query/subject vocabulary for intervals and strand. The multi-table design of gggenomes informed how ggchord keeps sequences, features and links together when users focus, orient or align a region. [ggplot2](https://ggplot2.tidyverse.org/) · [BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/) · [gggenomes](https://thackl.github.io/gggenomes/)

**Reading whole genomes and gene order.** Circos informed the use of sectors and ribbons to follow a relationship around a circle. The project compared circlize for arranging concentric tracks and trackViewer for quantitative tracks. For linear comparisons, clinker showed how arrows and links can make conserved gene order visible. gggenes and genoPlotR provided comparisons for arrow direction, aligned regions and shared genomic scales. [Circos](https://circos.ca/) · [circlize](https://jokergoo.github.io/circlize_book/book/) · [trackViewer](https://bioconductor.org/packages/trackViewer/) · [clinker](https://github.com/gamcil/clinker) · [gggenes](https://wilkox.org/gggenes/) · [genoPlotR](https://genoplotr.r-forge.r-project.org/)

**Making small features legible.** DNA Features Viewer informed the early work on annotation placement. Later reviews compared how CGView.js arranges neighbouring labels around a circle and how ggrepel accounts for the physical size of text. In ggchord, an outside label keeps a leader to its source interval. The ggview workflow informed the choice to preview a figure at its intended export size. [DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer) · [CGView.js](https://js.cgview.ca/) · [ggrepel](https://ggrepel.slowkow.com/reference/geom_text_repel.html) · [ggview](https://github.com/idmn/ggview)

**Connecting an overview to a detail.** Early Fusion proposals considered named panel areas and shared guides in patchwork, and the alignment of adjacent plots in aplot. ggmagnify provided a visual reference for showing which part of an overview has been enlarged. Fusion locates both ends of its connectors from the sequence identifier, source interval and displayed panel. [patchwork](https://patchwork.data-imaginist.com/articles/guides/layout.html) · [aplot](https://yulab-smu.top/aplot/) · [ggmagnify](https://hughjonesd.github.io/ggmagnify/)

**Reading individual letters.** ggmsa informed the compact alignment grid. The nucleotide and amino-acid chemistry palettes adapt colour values from ggmsa, with attribution in the package notice. The alignment design review also considered ggseqalign for pairwise displays and ggseqlogo for summarising columns. Jalview and ESPript were listed as further references for annotated alignments. [ggmsa](https://bioconductor.org/packages/ggmsa/) · [Palette credits](inst/NOTICE) · [ggseqalign](https://bioconductor.org/packages/ggseqalign/) · [ggseqlogo](https://omarwagih.github.io/ggseqlogo/) · [Jalview](https://www.jalview.org/) · [ESPript](https://espript.ibcp.fr/ESPript/ESPript/)

[Report an issue](https://github.com/DangJem/ggchord/issues) · [MIT license](LICENSE)
