Cross-panel `geom_link_ribbon()` bridges can connect any two matching intervals, yet magnification callouts are such a common figure pattern that `ggchord` provides two dedicated builders: **`fusion_magnify_auto()`** derives the zoomed detail window directly from your overview plot, while **`fusion_magnify_manual()`** pairs any two plots you prepare yourself — either standalone for a two-panel zoom or as a `+` layer inside a larger multi-panel `ggchord_fusion()`. Both record formal zoom metadata (`geometry$zoom_regions`), highlight the source stretch on the overview, and draw clean interval or border connectors.

## Derive a detail panel automatically with `fusion_magnify_auto()` {#auto}

When your detail view simply zooms into the **same layers** already present on an unfaceted overview, `fusion_magnify_auto()` eliminates duplicate plot construction. Pass the overview plot and a nonempty `region` data frame with canonical one-based closed bounds (`seq_id`, `start`, `end`). First inspect the complete circular overview `R` (100 bp) carrying two features (`20–35 bp` and `60–75 bp`):

{{step:fusion-auto-interval:overview}}

Calling `fusion_magnify_auto(overview, window, level = "feature")` locates `15–40 bp` on `R`, derives a linear `coord_collinear()` detail window, keeps the visible feature (`20–35 bp`), omits the out-of-window feature (`60–75 bp`), and joins both panels with a translucent magnification cone. By default, standalone magnification uses a two-column layout (`layout_fusion_grid(ncol = 2, widths = c(2, 1))`) and `guides = "collect"`.

{{example:fusion-auto-interval}}

Internally, `fusion_magnify_auto()` copies the source plot without modifying it, reuses prepared layer inputs for unchanged layers, clones compatible layout parameters (`gap`, `radius`, `curvature`, `align`), and drops circular-only center decorations (`label_kind = "sequence"`, `anchor = "center"`) when switching to a linear detail coordinate. Unsupported third-party layers trigger a clear error directing you to `fusion_magnify_manual()`.

## Pair a custom detail plot with `fusion_magnify_manual()` {#manual}

Frequently, a detail panel should reveal **new evidence** that was too dense to plot on the overview — a restriction site (`geom_site()`), gene labels, or a completely different visual encoding. In that case, build the overview and the windowed detail independently, then pair them with `fusion_magnify_manual(overview, detail, region)`. First inspect the prepared linear detail marking a single site at `25 bp` inside the `15–40 bp` window:

{{step:fusion-manual-interval:detail}}

Now attach it to the circular overview:

{{example:fusion-manual-interval}}

Standalone `fusion_magnify_manual()` defaults to `guides = "keep"` so custom legends in the detail panel do not accidentally collide with overview legends unless you explicitly ask for `guides = "collect"`. Notice that both panels must still expose the **exact same source interval** (`R 15–40 bp`): if the detail window stops at `38 bp`, `ggchord_fusion()` refuses to guess where the bridge attaches and reports the mismatch immediately.

## Add magnification bridges inside a multi-panel Fusion {#layer-syntax}

When your figure already contains three or more panels (like the six-panel flagship study), do not wrap pairs with nested standalone calls. Instead, build the full `ggchord_fusion()` composition first and add **`+ fusion_magnify_manual(from = ..., to = ..., region = ...)`** directly as a root layer naming the source and destination panel paths.

{{example:fusion-manual-layer}}

In `+` layer mode, supply `from` and `to` instead of `overview` and `detail`, and keep `layout` and `guides` on the enclosing `ggchord_fusion()`. You can stack multiple `+ fusion_magnify_manual(...)` declarations on the same root (for example, `D -> E` and `E -> F`), and each layer receives its own unique ID (`"fusion-magnify-1"`, `"fusion-magnify-2"`, or an explicit `id = ...`).

## Decoration parameters and connector geometry {#decoration}

Both `fusion_magnify_auto()` and `fusion_magnify_manual()` accept the same named decoration parameters through `...`:

| Parameter | Default | Effect |
| --- | --- | --- |
| `connector` | `"interval"` | `"interval"` joins source and detail interval fronts as a polygon; `"border"` draws dashed envelope lines to the facing edge of the detail panel |
| `highlight` | `TRUE` | Highlights the requested source stretch directly on the overview backbone |
| `fill`, `alpha` | `"#187B77"`, `0.12` | Translucent cone and overview highlight fill |
| `colour`, `linewidth` | `"#187B77"`, `0.4` | Border stroke colour and line width (mm) |
| `linetype` | `NULL` | `solid` for `"interval"`, `dashed` for `"border"`, or any grid line type (`"dotted"`, `"longdash"`, etc.) |
| `id` | `NULL` | Optional unique layer ID used in `export_ggchord_layout()` |

Notice an important geometric warning for `"interval"` connectors: if two horizontal `coord_collinear()` panels sit **side-by-side** in a two-column layout, their matching intervals share the same horizontal midline and the polygon collapses to zero area! Stack horizontal collinear views vertically (`ncol = 1`) or switch to `connector = "border"` so the magnification envelope opens cleanly toward the detail frame.


## Selecting repeated instances or facets inside `region` {#selectors}

When an overview panel contains duplicate copies of the same accession — such as two banks of a Sankey diagram, two windows of one genome, or faceted subgroups — a three-column `region` table (`seq_id`, `start`, `end`) cannot uniquely identify which copy to magnify. `ggchord_magnify_spec()` supports four optional disambiguation columns directly inside `region`:

| Optional column | Mode | Role |
| --- | --- | --- |
| `from_instance` | Auto & Manual | Selects the exact display instance on the overview panel (e.g., `"left:OQ646790.1"`) |
| `to_instance` | Auto & Manual | Names the derived window ID (Auto) or selects the target copy (Manual) |
| `from_facet` | Manual only | List-column of named single-value lists selecting the source facet panel |
| `to_facet` | Manual only | List-column of named single-value lists selecting the destination facet panel |

Notice that `from_facet` and `to_facet` are available **only in Manual mode**: `fusion_magnify_auto()` requires an unfaceted overview (`FacetNull`) so the derived detail stays unambiguous. Also, duplicate rows in `region` sharing the exact same `(seq_id, start, end)` and selectors are rejected immediately (`duplicate region declarations require distinct instance selectors`) so no highlight polygon paints twice over itself silently.

## Comparing `connector = "interval"` vs. `connector = "border"` {#connectors}

Choose the connector style based on both geometry and visual clarity:
- **`"interval"` (default)** computes two physical backbone fronts (`ggchord_fusion_front()`) and joins them into one closed translucent polygon. When you zoom a sequence whose display axis runs opposite to the overview, `ggchord_render_zoom()` detects whether swapping endpoints reduces total corner distance and untwists the magnification cone automatically — because a magnification outline marks a **region**, not an inverted alignment match!
- **`"border"`** groups all source highlights connecting the same pair of facets and draws one clean envelope of dashed leader lines from the outermost source tips to the facing border of the detail panel. Prefer `"border"` whenever **multiple non-contiguous regions** feed one zoomed panel, whenever `expand` pads far beyond the highlight, or whenever horizontal collinear panels sit side-by-side where an `"interval"` polygon would collapse to zero area.

Setting `highlight = FALSE` keeps the connector envelope while suppressing the shaded band over the overview backbone — useful when a thin backbone already carries dense gene arrows or SNP markers you do not want veiled by translucent colour.

## What `fusion_magnify_auto()` records for provenance {#provenance}

Every zoom declaration exports a full metadata row inside `export_ggchord_layout(comp, stages = "geometry")$geometry$zoom_regions`. Alongside `seq_id`, `start`, and `end`, Auto mode records `detail_start`, `detail_end`, `detail_local_start`, `detail_local_end`, `source_origin`, `expand`, `requested_level`, `effective_level`, `level_reason`, `window_status`, `omitted_layers`, `omitted_layout`, and `statistic_inheritance` (`"source_domain"` for Feature detail, `"not_applicable"` for Residue detail). Checking that table programmatically verifies that every dropped circular decoration or clipped expansion was deliberate and fully documented rather than silent data loss.


## Choosing Auto, standalone Manual, or `+` layer Manual {#decision}

Pick the lightest magnification pattern that matches your figure's architecture:

| Pattern | Best fit | Key trade-off |
| --- | --- | --- |
| `fusion_magnify_auto(overview, region)` | Detail shows the exact same layers as an unfaceted overview | Zero duplicate plotting code; cannot add brand-new layers inside Auto unless editing aesthetics/titles |
| `fusion_magnify_manual(overview, detail, region)` | Two-panel zoom where the detail introduces new annotations, sites, or distinct styling | Full freedom over both plots; requires declaring matching window bounds yourself |
| `+ fusion_magnify_manual(from = ..., to = ..., region = ...)` | Three-or-more panel compositions (e.g., `D -> E` and `E -> F` inside one root) | Integrates seamlessly with custom `layout_fusion()` and root `geom_link_ribbon()` layers |

Avoid combining Auto and hand-duplicated `geom_link_ribbon()` callouts for the same window: let the formal Magnify declaration own the highlight and leader geometry so `export_ggchord_layout()` logs every zoom cleanly in `geometry$zoom_regions`.

## Preserving biological clarity across dense zoom regions {#clarity}

When several adjacent genes fall inside a single zoom window, resist shrinking arrow thickness or font sizes on the overview just to cram labels everywhere. Let the overview stay clean and uncluttered — showing only major structural blocks and the translucent zoom highlight — and move gene names, domain marks, or site pins exclusively into the magnified detail view. That clear division of labor between context (overview) and evidence (detail) is the single biggest readability win that `fusion_magnify_auto()` and `fusion_magnify_manual()` bring to comparative genomics figures.
