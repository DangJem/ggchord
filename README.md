<!-- Generated from website/readme-template.md and website/readme-text.json. -->
<p align="center">
  <img src="man/figures/logo.png" alt="ggchord" width="280">
</p>

🌐 **Switch language** · [English](README.md) · [现代汉语](README-Hans.md)

# ggchord

ggchord is a ggplot2 extension for genomic and sequence visualization in R. It uses one layered grammar across synteny plots, circular plasmid maps, alignment dot plots, residue grids, and linked multi-panel figures.

> [!IMPORTANT]
> **Full API overhaul in progress.** This branch (`v0.50.0-beta.2`, `DESCRIPTION` version `0.49.9002`) is a ground-up rewrite toward `v0.50.0`. **No backward compatibility, compatibility shims, deprecation period, or migration support will be provided**—neither with `v0.29.0` and earlier releases nor between pre-`v0.50.0` development snapshots. Public functions, arguments, defaults, and table contracts may change directly without transition. If existing scripts rely on the old API, pin the GitHub release **[v0.29.0](https://github.com/DangJem/ggchord/releases/tag/v0.29.0)**. When testing this branch, keep the installed package, documentation, and examples on the same commit.

[Quick start](#quick-start) · [Offline tutorial](vignettes/ggchord_vignette.Rmd) · [Website](https://dangjem.github.io/ggchord/)

<a id="modules"></a>
## Plotting views

| Category | What it shows | Coordinates |
| --- | --- | --- |
| [I · Multi-sequence synteny](#multi-sequence) | Homologous blocks, gene order, and strand orientation across genomes. | `coord_chord()` · `coord_collinear()` · `coord_spokes()` · `coord_sankey()` |
| [II · Circular maps](#circular-maps) | Genes, primers, restriction sites, and quantitative tracks on single or concentric rings. | `coord_circular()` |
| [III · Alignment dot plots](#alignment) | Pairwise local alignments, inversions, and k-mer repeat structure. | `coord_dotplot()` |
| [IV · Sequence & alignment grids](#sequence-grid) | Nucleotide or protein alignments with gaps, consensus rows, sequence logos, and pairing arcs. | `coord_grid()` |
| [V · Multi-view composition](#composition) | Linked overview and magnified panels bridged by shared sequence intervals. | `ggchord_fusion()` |

<a id="examples"></a>
## Real-data examples

<a id="multi-sequence"></a>
### I · Multi-sequence synteny

<table>
  <tr>
    <td width="50%"><strong>Chord · four-genome overview</strong><br><a href="man/figures/readme/showcasechord.png"><img src="man/figures/readme/showcasechord.png" alt="Four-genome chord diagram with labelled genes and alignment ribbons" width="460"></a><br>Four reference genomes arranged on a circle with strand-aware gene arrows and BLAST ribbons coloured by percent identity.</td>
    <td width="50%"><strong>Collinear · parallel rows and gene order</strong><br><a href="man/figures/readme/showcasecollinear.png"><img src="man/figures/readme/showcasecollinear.png" alt="Four-genome collinear plot with strand-separated genes and cross-row ribbons" width="460"></a><br>Parallel sequence rows on a shared base-pair scale, making conserved gene order and inversions easy to trace.</td>
  </tr>
</table>

<table>
  <tr>
    <td width="50%"><strong>Spokes · radiating axes</strong><br><a href="man/figures/readme/flagradial.png"><img src="man/figures/readme/flagradial.png" alt="Four-genome spokes plot with radial synteny ribbons" width="460"></a><br>Each reference runs along a straight radial spoke, opening angular space for dense cross-genome ribbons.</td>
    <td width="50%"><strong>Sankey · mirrored query and subject columns</strong><br><a href="man/figures/readme/flagsankey.png"><img src="man/figures/readme/flagsankey.png" alt="Four-genome Sankey plot with mirrored query and subject columns" width="460"></a><br>Each genome appears in both columns so directional query-to-subject alignments read cleanly from left to right.</td>
  </tr>
</table>

<a id="circular-maps"></a>
### II · Circular maps

<table>
  <tr>
    <td width="50%"><strong>Single-ring · pETDuet-1 plasmid map</strong><br><a href="man/figures/readme/completeduet.png"><img src="man/figures/readme/completeduet.png" alt="pETDuet-1 circular plasmid map with features, primers, and restriction-site labels" width="460"></a><br>Genes, directional primers, and 58 restriction sites around one vector, with co-cutting enzymes grouped onto shared leader lines.</td>
    <td width="50%"><strong>Multi-ring · concentric plasmid lineage</strong><br><a href="man/figures/readme/flagrings.png"><img src="man/figures/readme/flagrings.png" alt="Three concentric circular plasmid maps with outer GC% track and conserved cassette ribbons" width="460"></a><br>Three concentric vectors (pUC19, pBluescript II SK(+), and pcDNA3.1(+)) with an outer GC% track and cassette ribbons highlighting the inverted f1 origin.</td>
  </tr>
</table>

<a id="alignment"></a>
### III · Alignment dot plots

<a href="man/figures/readme/flagdotplot.png"><img src="man/figures/readme/flagdotplot.png" alt="Four-by-four alignment dot plot combining binned 9-mer matches and local HSP segments" width="520"></a>

4 × 4 comparison combining 1 kb × 1 kb binned 9-mer exact matches (952,368 forward hits) with 78 local alignments coloured by percent identity and scaled by length.

<a id="sequence-grid"></a>
### IV · Sequence & alignment grids

<a href="man/figures/readme/flaggrid.png"><img src="man/figures/readme/flaggrid.png" alt="Chalcone synthase protein alignment grid with sequence logo, conservation bars, and catalytic motif track" width="560"></a>

Eight plant chalcone synthase (CHS) protein sequences (columns 306–365) with a biochemical residue palette, 4.3-bit sequence logo, Shannon conservation track, and catalytic-site annotations.

<a id="composition"></a>
### V · Multi-view composition

<a href="man/figures/readme/flagfusion.png"><img src="man/figures/readme/flagfusion.png" alt="Six-panel Fusion figure linking whole-genome views to a magnified locus and 60 bp CDS detail" width="560"></a>

Six linked panels pairing chord (A), horizontal Sankey (B), spokes (C), and collinear overview (D) with a magnified gene window (E) and the first 60 bp of a CDS on OQ646790.1 (F, 11,006–11,065 bp).

[Input files](examples/) · [Figure source](tools/make-readme-plots.R) · [Data preparation](data-raw/) · [Data sources and attribution](website/ASSET-SOURCES.md)

<a id="get-started"></a>
## Get started

<a id="installation"></a>
### Installation

Clone this repository (or download the archive of the commit you want to match), start R in the directory containing `DESCRIPTION`, and install locally:

```r
install.packages("remotes")
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
```

Verify the installed version in a fresh R session with `packageVersion("ggchord")`. Earlier releases are available under [GitHub Releases](https://github.com/DangJem/ggchord/releases).

<a id="quick-start"></a>
### Quick start

Define sequence lengths in one table and pairwise interval matches in another, then compose layers with `+`:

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

<a href="man/figures/readme/readme-first-plot.png"><img src="man/figures/readme/readme-first-plot.png" alt="Two sequence arcs labelled A and B joined by a ribbon from positions 20–40 on A to 30–50 on B" width="540"></a>

Swap `coord_chord()` for `coord_collinear()`, `coord_spokes()`, or `coord_sankey()` to render the same tables in another coordinate system.

<a id="output"></a>
### Preview and save

Use `view_ggchord()` to preview at the exact target export size so text wrapping and label clearance match `ggsave()`:

```r
view_ggchord(comparison, width = 7, height = 5, units = "in")
library(ggplot2)
ggsave("ggchord.png", comparison, width = 7, height = 5, units = "in", dpi = 144)
```

<a id="design-inspiration"></a>
## Design inspiration

`ggchord` builds on ideas from across the R and bioinformatics visualization ecosystems while keeping an independent layered implementation:

- **Layered grammar and multi-table genomics:** [ggplot2](https://ggplot2.tidyverse.org/) defines the `aes()` / `geom_*()` / `scale_*()` / `coord_*()` / `theme()` separation. [gggenomes](https://thackl.github.io/gggenomes/) influenced our tidy multi-table workflow, paired-end field naming (`seq_id` / `seq_id2`), window focusing, feature stacking, and local sequence flipping. Dedicated readers parse external formats such as [BLAST](https://blast.ncbi.nlm.nih.gov/doc/blast-help/) tabular output into canonical tables; plotting itself never runs alignments.
- **Circular and linear synteny:** [Circos](https://circos.ca/) and [circlize](https://jokergoo.github.io/circlize_book/book/) shaped the visual hierarchy of circular sectors, ribbons, and concentric tracks. For linear gene-cluster views, [clinker](https://github.com/gamcil/clinker), [gggenes](https://wilkox.org/gggenes/), and [genoPlotR](https://genoplotr.r-forge.r-project.org/) provided key references for directional gene arrows and synteny blocks.
- **Annotations, labels, and print-size previews:** [DNA Features Viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer) and [ggrepel](https://ggrepel.slowkow.com/reference/geom_text_repel.html) informed feature lane packing and text-box-aware label repulsion. Single-sequence plasmid maps also draw on the layout conventions of interactive molecular-biology editors. [ggview](https://github.com/idmn/ggview) inspired previewing plots at their intended export dimensions before saving with `ggsave()`.
- **Residue grids and multi-panel composition:** [ggmsa](https://bioconductor.org/packages/ggmsa/) and [ggseqlogo](https://omarwagih.github.io/ggseqlogo/) inspired compact alignment matrices and sequence logos; adapted residue chemistry palettes and upstream licenses are documented in [inst/NOTICE](inst/NOTICE). [patchwork](https://patchwork.data-imaginist.com/) and [ggmagnify](https://hughjonesd.github.io/ggmagnify/) informed multi-panel layouts and overview-to-inset cues, which `ggchord_fusion()` extends to connect panels by real sequence intervals.

[Report an issue](https://github.com/DangJem/ggchord/issues) · [MIT license](LICENSE.md)
