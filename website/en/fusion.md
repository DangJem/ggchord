Showing a complete viral genome next to a 200 bp gene cluster or a 60 bp nucleotide motif inside a single coordinate frame is physically impossible: at whole-genome scale, individual bases shrink below a pixel and adjacent coding arrows fuse into an unreadable bar. `ggchord_fusion()` solves this by composing independent `ggchord` plots, Cartesian `ggplot2` charts, or nested Fusion trees onto a single canvas while keeping every child plot's coordinate system, axis ticks, and source provenance completely separate. Cross-panel layers can then anchor true biological intervals or landmarks straight onto each child's own backbone without fabricating a shared coordinate grid.

## Why independent panels beat a single distorted frame {#why}

Multi-scale biological figures routinely fail when users try to cram incompatible resolutions into one `facet_wrap()` or one manually shifted axis. Facets still share a single `Coord` implementation and assume compatible panel geometry; forcing a circular chord diagram, a vertical collinear stack, and a nucleotide alignment grid into one coordinate object breaks both physical proportions and ruler semantics. `ggchord_fusion()` takes the opposite architectural stance: each entry in `panels` remains a self-contained `ggplot` object with its own `data`, `mapping`, `Coord`, `scale_*()`, and panel styling. The composition owns only the device-local allocation of panel rectangles, optional root-level plot furniture (`labs()`, `theme()`), guide collection policy, and cross-panel connections or magnification overlays.

That separation also protects scientific integrity. Passing a sequence into two panels never duplicates or alters the underlying source record, never merges two incompatible coordinate units (`bp` vs. `aa`), and never rewrites local axis limits behind the scenes. Every child renders against the same target-device dimensions in millimetres, so the final interval fronts, curve handles, and legend boxes agree precisely across PNG, PDF, and SVG outputs. The default canvas background is warm ivory (`ggchord_ivory`), spanning the gaps between panels; change it on the root with `theme(plot.background = element_rect(fill = ...))` while leaving each child's `panel.background` intact.

## Place independent views side by side {#draw}

Start with two separate plots that share no sequences and no coordinate family: sequence `A` (100 bp) drawn inside `coord_circular()`, and sequence `B` (80 bp) drawn along a vertical `coord_collinear(axis = "y")` backbone. Passing them as a named list to `ggchord_fusion()` gives each view a stable panel identifier (`"overview"` and `"detail"`). Unnamed entries receive automatic sequential identifiers (`"view-1"`, `"view-2"`, and so on), though explicit names are strongly recommended whenever you plan to add cross-panel links, magnification declarations, or custom layouts.

{{example:fusion-panels}}

Notice what the composition preserves at this stage: the left panel keeps its circular `1..100` ruler and closed arc, while the right panel keeps its vertical `1..80` directional arrow. Neither panel knows the other exists yet. Adding `layout_fusion_grid(ncol = 2)` with `+` replaces the default automatic grid layout (`NULL` selects `layout_fusion_grid()` with a near-square arrangement). Every child plot can be printed, saved, or inspected independently before entering the list, which keeps complex multi-panel scripts modular and easy to debug one panel at a time.

## Bridge matching intervals across two sequences {#adapt}

To express a biological match between the two views, add `geom_link_ribbon()` directly onto the `ggchord_fusion()` root rather than inside either child plot. Map `panel_path` and `panel_path2` alongside the canonical interval columns (`seq_id`, `start`, `end`, `seq_id2`, `start2`, `end2`). Because both endpoints are resolved inside the target leaf panels' registered source maps, the ribbon exits sequence `A` exactly at `20–40 bp` on the circular arc and enters sequence `B` exactly at `30–50 bp` on the vertical row.

{{example:first-fusion}}

The root layer accepts only identity `Stat` and identity `Position` (`geom_link_ribbon()` and `geom_link_line()`), and supports `curve` or `straight` routing along with scalar fixed styles (`fill`, `colour`, `alpha`, `linewidth`, `linetype`) or mapped aesthetics. Parameter `bulge` and non-identity stats are rejected at registration time because cross-panel bridges operate in physical millimetre space between already projected backbone fronts. If a panel path does not exist or an interval lies outside the panel's visible range, `ggchord_fusion()` stops immediately with a diagnostic naming the offending path and candidate endpoints instead of silently dropping the relationship.

## Turn the same bridge into a single-sequence zoom {#same-seq}

Nothing about `geom_link_ribbon()` forces the two panels to display different accessions. When both panels show the **same** source sequence — one full-length (`1–1,000 bp`) in `coord_circular()` and one windowed (`180–440 bp`) in `coord_collinear()` via `layout_sequences(windows = ...)` — the exact same cross-panel ribbon becomes an exact magnification callout. Matching `200–420 bp` on `full` to `200–420 bp` on `zoom` ties every exon or coding arrow inside the window back to its global position without hand-drawn polygon annotations.

{{example:fusion-same-seq-zoom}}

Orientation deserves close attention here. On a clockwise circular backbone placed directly above a left-to-right linear ruler, bases `200..420` run right-to-left along the bottom arc, so connecting `200 -> 200` and `420 -> 420` would truthfully twist the ribbon once across itself. Setting `layout_sequences(orientation = -1)` and `coord_circular(start_angle = 90)` aligns the bottom arc left-to-right with the collinear window below, letting the ribbon fan straight down without twisting. Always verify strand and backbone orientation before assuming a crossing ribbon is a software defect: crossings in `ggchord_fusion()` reflect the true endpoint order registered in each panel.

## Core contract and valid root components {#contract}

A `ggchord_fusion()` object accepts a focused, well-defined set of additions via `+`:

| Component | Purpose on the Fusion root | Key restriction |
| --- | --- | --- |
| `geom_link_ribbon()` | Cross-panel interval bridges (`start..end`, `start2..end2`) | Identity `Stat`/`Position`; requires `panel_path`, `panel_path2` |
| `geom_link_line()` | Cross-panel point links (`pos`, `pos2`) | Requires `panel_path`, `panel_path2` |
| `fusion_magnify_auto()` / `fusion_magnify_manual()` | Overview-to-detail magnification overlays | Must use `from` and `to` paths when added with `+` |
| `layout_fusion_grid()` / `layout_fusion()` | Panel rectangle allocation | Replaces any earlier layout on the root |
| `scale_for()` | Joint visual scale trained across selected layers | Visual aesthetics only; rejects `y` and `tracks` |
| `render_policy()` | Fixed or adaptive legend sizing policy | Governs root-level guide measurement |
| Visual `scale_*()`, `theme()`, `guides()`, `labs()` | Shared styling and root plot title/caption/margin | Root scales cannot map `x` or `y` |

Attempting to call `ggplot_build()` directly on a Fusion composition intentionally fails with a reminder to use `print()`, `grid.draw()`, `ggsave()`, or `export_ggchord_layout()`, because physical millimetre layout depends on the target graphics device rather than a single dummy panel.

## Common mistakes when starting with Fusion {#pitfalls}

First, avoid putting `library(ggplot2)` after `library(ggchord)` without naming your `aes()` arguments: `ggplot2::aes()` masks `ggchord::aes()`, so positional shorthand like `aes(seq_id, start, end)` fails inside `geom_gene()` and `geom_link_ribbon()`. Writing explicit roles (`seq_id = seq_id, start = start, end = end`) works cleanly regardless of package attach order. Second, remember that explicit panel IDs must be unique, nonmissing, non-blank strings without control characters; whitespace-only or duplicate names fail immediately. Third, note that `coord_dotplot()` panels do not register single-axis backbone endpoints, so root bridges cannot attach directly to a dot-plot panel — use `map_ggchord_position()` with `axis = "x"` or `axis = "y"` when pairing dot plots with marginal collinear tracks.

Finally, inspect your composition with the target `width` and `height` early. Because `ggchord_fusion()` wraps its build inside `grid::recordGrob()`, resizing a preview pane or exporting at different dimensions triggers a fresh millimetre-exact rebuild so ribbons, ticks, and margins never distort or detach from their sequences.


## How `ggchord_fusion()` builds a figure internally {#build-order}

Understanding the three-phase build order explains why Fusion behaves so predictably across PNG, PDF, and SVG devices:

1. **Source preparation (`ggchord_fusion_prepare_sources()`)**: each leaf plot's data callback runs exactly once per render pass, and derived `fusion_magnify_auto()` windows reuse unchanged prepared layers from their parent plot so large GFF3 or alignment tables are never parsed twice.
2. **Joint scale training (`ggchord_fusion_train_scales()`)**: any root `scale_for()` table probes its target layers, gathers post-transform values before palette mapping, freezes the union limits, and distributes that locked scale back down to each participating leaf.
3. **Auto-magnification inheritance (`ggchord_fusion_auto_scales()`)**: derived detail panels inherit frozen visual scales and track domains from their parent unless overridden explicitly inside `detail = function(p) ...`.

Only after those three phases finish does `ggchord_build_fusion_core()` reserve outer title/caption margins and collected legend boxes, measure child viewports in physical millimetres, resolve every cross-panel `panel_path` against each leaf's registered source map, and draw bridges strictly on top of panel backgrounds. That strict separation is why changing `layout_fusion_grid()` weights or tweaking a panel's background fill never alters source statistics, colour mappings, or biological endpoint coordinates.
