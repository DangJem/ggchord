Showing a whole genome and a 60 bp nucleotide motif inside a single coordinate frame is physically impossible — at whole-genome scale, individual bases shrink below a pixel. `ggchord_fusion()` solves this by composing independent `ggchord` panels on one canvas and bridging matching source intervals across panels with true biological links.

## Place independent views side by side {#draw}

Start with two separate plots: A (100 bp) in `coord_circular()` and B (80 bp) in vertical `coord_collinear()`. Pass them as a named list to `ggchord_fusion()` and arrange them with `layout_fusion_grid()`.

{{example:fusion-panels}}

Each panel preserves its own coordinate system and ruler (`1..100` vs. `1..80`). At this stage the two panels simply share a layout grid without any cross-panel link.

## Bridge matching intervals across panels {#adapt}

Add a `geom_link_ribbon()` layer directly onto the `ggchord_fusion()` root and map `panel_path` / `panel_path2` alongside standard `seq_id/start/end` bounds. The ribbon connects 20–40 bp on A in `overview` straight to 30–50 bp on B in `detail`.

{{example:first-fusion}}

Here `overview` and `detail` hold two different sequences (A and B), so the bridge represents a cross-sequence match. When both panels display the **same** sequence — one full-length, one windowed — the identical cross-panel ribbon acts as an exact magnification callout.

## Where to go next {#shared-guides}

Control shared legends and panel proportions in [panel layout and shared guides](fusion-panels-guides.md), connect exact biological endpoints in [source-linked panels](fusion-source-links.md), build overview-to-zoom figures in [automatic and manual detail views](fusion-magnification.md), zoom down to bases in [magnify to real characters](fusion-characters.md), or position asymmetric rectangles with [custom Fusion layouts](fusion-custom-layout.md).

> **Related topics in Data and operations:** [Scale scope](scale-scope.md), [Legends and keys](legends.md), and [Measure and save](output.md).

## Flagship figures {#flagships}

Follow one homologous locus across six coordinated panels — from four-genome overviews into a collinear gene cluster and down to 60 individual nucleotides.

{{flagships:fusion}}
