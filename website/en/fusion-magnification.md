For a magnified view, readers should be able to trace the exact same stretch of sequence between an overview panel and a zoomed detail panel. `ggchord` supports three ergonomic patterns: fully automatic magnification (`fusion_magnify_auto()`), two-panel manual pairing (`fusion_magnify_manual(overview, detail, region)`), and **layer-style magnification** (`+ fusion_magnify_manual(from = ..., to = ...)`) inside an existing multi-panel `ggchord_fusion()`.

## Derive an annotation window automatically {#auto}

Give `fusion_magnify_auto()` a complete circular overview and one source interval (`15–40 bp` on R). With `level = "feature"`, `ggchord` derives the zoomed linear detail panel automatically, keeping only the in-window feature (`20–35 bp`) while dropping the out-of-window feature (`60–75 bp`).

First inspect the uncut circular overview with both features:

{{step:fusion-auto-interval:overview}}

Now call `fusion_magnify_auto()` to derive the zoomed panel and bridge ribbons automatically:

{{example:fusion-auto-interval}}

## Prepare a custom detail panel manually {#manual}

When you want completely different layers in the detail panel (here marking a single site at `25 bp` inside a `15–40 bp` display window), prepare the detail plot yourself and join both leaves with `fusion_magnify_manual(overview, detail, region)`.

Inspect the prepared linear detail on its own:

{{step:fusion-manual-interval:detail}}

Now attach it to the circular overview:

{{example:fusion-manual-interval}}

## Add magnification bridges inside a multi-panel `ggchord_fusion()` {#layer-syntax}

When your figure already contains three or more panels (as in the [six-panel Fusion flagship](case-fusion.md)), you do not have to wrap only two plots. Instead, compose all panels inside `ggchord_fusion()` first, then add **`+ fusion_magnify_manual(from = "overview", to = "detail", region = reg)`** directly as a layer naming the source and destination panels:

{{example:fusion-manual-layer}}

Next: zoom all the way down from a 57 kb whole genome to individual nucleotides in [Magnify to real characters](fusion-characters.md).
