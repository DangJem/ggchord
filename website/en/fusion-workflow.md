Multi-panel compositions introduce failure modes that single-panel plots never encounter: a bridge referencing a typoed panel name, a legend box exceeding the target canvas height, a zoom window clipped silently against a sequence boundary, or a child plot succeeding on screen while overflowing in a narrow PDF journal column. Rather than guessing from pixels, `ggchord` exposes the exact same measurement, diagnostic, and export tools for `ggchord_fusion()` compositions that you use on single plots.

## Audit a composition with `diagnose_ggchord()` and `export_ggchord_layout()` {#audit}

Both `diagnose_ggchord()` and `export_ggchord_layout()` accept a `ggchord_fusion()` composition together with explicit target device dimensions (`width`, `height`, `units`, `device`, `dpi`). Passing `stages = c("source", "geometry")` inspects both the original biological inputs and the final millimetre-measured layout — including `geometry$zoom_regions`, where every `fusion_magnify_auto()` or `fusion_magnify_manual()` call records its requested bounds, effective expanded window, resolved display level (`"feature"` or `"residue"`), decision reason, and whether `expand` hit a boundary (`"complete"` vs. `"expand_clipped"`).

{{example:fusion-diagnose-query}}

Read the returned fields carefully:
- `measurement_status = "measured"` confirms the layout was measured against the requested `8 × 4 in` PDF device rather than a private fallback estimate.
- `n_issues = 0` confirms zero reference mismatches, boundary violations, or label collisions across either panel.
- `detail_start = 70` and `detail_end = 560` reflect `start = 150, end = 480` padded by `expand = 80 bp`, while `start = 150` and `end = 480` remain the exact unpadded highlight bounds.
- `effective_level = "feature"` and `level_reason = "explicit_feature"` document why feature arrows rather than residue tiles were rendered.

When a single child panel or root link fails during `export_ggchord_layout()`, Fusion records the error against its full `panel_path` and `layer_id` while healthy sibling panels still finish exporting intact. That isolation makes debugging a six-panel flagship vastly faster than chasing one opaque traceback.

## Choose `render_policy()` for root-level legends {#policy}

Attach `render_policy(mode = "fixed")` (or `"adaptive"`) directly to a `ggchord_fusion()` root when controlling how cross-panel legends negotiate space with panel rectangles:
- **`mode = "fixed"`** (the common choice for publication figures with carefully tuned font sizes) honours your explicit `legend.key.width`, `legend.key.height`, and `text` sizes directly. It warns if labels exceed an explicitly fixed bar length rather than shrinking everything silently.
- **`mode = "adaptive"`** evaluates remaining panel space iteratively via `ggchord_guide_joint_layout()` and stops with an explicit error if the collected guide boxes leave any automatic panel smaller than `15 mm`.

Notice that in the six-panel flagship study (`case-fusion`), each overview panel sets `render_policy(mode = "fixed")` so the shared `Identity` ruler keeps crisp, readable tick numbers instead of shrinking across a crowded multi-panel layout.

## Root plot decorations and safe paper margins {#decorations}

You can attach publication titles, subtitles, captions, tags, and outer margins directly onto the `ggchord_fusion()` root with `labs()` and `theme(plot.title = ..., plot.margin = ...)`. Internally, `ggchord_fusion_decoration()` builds a native gtable wrapper that hides meaningless dummy `0..1` coordinate axes while reserving exact physical millimetre space for the title, subtitle, caption, and outer margins. All child panels, cross-panel ribbons, and collected guide boxes render inside the remaining inner content viewport, and `export_ggchord_layout()` translates all exported bounds back into full-canvas millimetres so every obstacle and label matches the final saved file.

If root titles and outer margins leave less than `15 mm` for the composition interior, Fusion stops immediately (`native plot decorations and margins leave insufficient composition space`) rather than crushing panels into unreadable slivers.

## Preview and export at exact target dimensions {#export}

Because `grid.draw.ggchord_fusion()` wraps the composition inside `grid::recordGrob()`, replaying the same plot object at a different aspect ratio rebuilds every panel, interval front, and Bezier handle cleanly against the **new** device metrics. Still, previewing at an arbitrary IDE pane size hides label crowding that appears at final journal dimensions. Use `view_ggchord()` with exact physical units during iteration, then save your final graphic with standard `ggplot2::ggsave()`:

```r
# Preview at final two-column journal dimensions (180 × 120 mm)
view_ggchord(comp, width = 180, height = 120, units = "mm", device = "png", dpi = 150)

# Export vector PDF and high-resolution raster PNG from the same object
ggplot2::ggsave("fusion-figure.pdf", plot = comp, width = 180, height = 120, units = "mm")
ggplot2::ggsave("fusion-figure.png", plot = comp, width = 180, height = 120, units = "mm", dpi = 300)
```

Before finalizing any multi-panel Fusion figure, run through this five-point check:
1. Run `diagnose_ggchord(comp, width = ..., height = ..., units = ..., device = "pdf")` at your final export size and verify `measurement$status == "measured"`.
2. Inspect `export_ggchord_layout(comp, stages = "geometry", ...)$geometry$zoom_regions` to confirm `window_status`, `effective_level`, and exact source bounds.
3. Confirm every repeated sequence (`coord_sankey()`, faceted views, multi-window plots) carries explicit `instance_id` / `facet` / `ring_id` selectors.
4. Check gutters between connected panels (`gap >= 6 mm` or relative gutter `0.05–0.08`) so curves clear tick labels cleanly.
5. Inspect the exported **PDF/SVG** alongside the PNG at `100%` zoom, verifying font embedding, stroke sharpness, and warm ivory background consistency across panel borders.


## Complete reference of Fusion export tables and diagnostics {#export-tables}

When scripting automated quality checks over multi-panel figures, `export_ggchord_layout(comp, stages = c("source", "mapped", "statistic", "position", "geometry"), width = ..., height = ..., units = "in", device = "pdf")` exposes structured fields specifically tailored to compositions:

| Field in exported object | Contents | Practical audit question |
| --- | --- | --- |
| `measurement$status` | `"measured"` vs. estimated fallback | Were panel rectangles and font metrics measured on the real export device? |
| `geometry$zoom_regions` | Requested vs. derived bounds, `effective_level`, `level_reason`, `window_status` | Did `expand` hit a boundary, and why was Feature or Residue chosen? |
| `geometry$residue_cells` | Observed bases/residues, `column`, `source_pos`, `panel_path` | Are gaps intact and every letter tied to its real source position? |
| `geometry$metrics` | Per-panel measurement status, convergence, and refinement pass count | Did every leaf panel converge cleanly without overflow? |
| `routing_obstacles` | Measured mm bounding boxes for titles, captions, axes, legends, and labels | Did any root decoration crowd or collide with a connector path? |
| `stage_status` | Per-layer stage availability and error messages keyed by `panel_path` | Did any sibling panel fail silently while others succeeded? |

## Diagnosing cross-panel partial failures cleanly {#partial-failures}

Unlike naive plot assemblers that abort with a single unhelpful message when one sub-panel errors, Fusion isolates failures during both source preparation and style building:
- If a single root `geom_link_ribbon()` fails aesthetic mapping, `ggchord_build_fusion_core()` retries valid subsets (`ggchord_fusion_subset_ribbons()`) so healthy sibling ribbons retain their shared scale and guides during `diagnose_ggchord()`.
- If one leaf panel errors inside a nested composition, the parent records the exact nested `panel_path` vector (e.g., `c("upper", "arc")`) and error message while sibling panels continue exporting their full stage tables.

Always treat a non-empty `issues` table from `diagnose_ggchord(comp, width = ..., height = ..., units = ..., device = "pdf", action = "report")` as an actionable checklist before submitting a figure to a journal or publishing it on a website. Note also that `action = "stop"` converts error-level diagnostics straight into a hard pipeline failure inside automated report builds, catching broken paths, clipped legends, or missing source coordinates before a figure ever reaches print.

## Cross-device consistency checklist (PNG, PDF, SVG) {#devices}

Different graphics backends measure fonts slightly differently:
- On **PDF**, verify font metrics with `device = "pdf"` when auditing tight `identity_pct` colour bars or multi-line gene labels; PDF embeds vector curves cleanly without raster pixelation.
- On **SVG**, check text widths and background rectangle seams at `100%` browser zoom so `ggchord_ivory` joins invisibly between adjacent panels.
- On **PNG**, keep `dpi >= 300` for print or `120–150` for screen previews (`view_ggchord()` defaults to `dpi = 150`); note that `ggsave()` preserves physical millimetre spacing identically across all three devices because `ggchord_fusion()` computes every viewport from physical device millimetres rather than raw pixel counts.


## Keeping multi-panel scripts fast, reproducible, and maintainable {#repro}

Large multi-genome Fusion compositions combine several data tables, derived magnification windows, and exact millimetre device measurements. Four engineering habits keep scripts fast and reproducible across collaborators and R sessions:
1. **Load data once outside plotting helpers**: pass already-parsed GFF3, BLAST, or alignment tables into child plot builders rather than calling `read_*()` inside anonymous callbacks.
2. **Use explicit `panel_path`, `layer_id`, and `instance_id` values**: avoid unnamed `panels` lists (`view-1`, `view-2`) and avoid positional `aes()` shorthands that break if `ggplot2` is attached after `ggchord`.
3. **Version-pin your figure export block**: keep `width`, `height`, `units`, and `dpi` in one named list shared between `diagnose_ggchord()`, `export_ggchord_layout()`, `view_ggchord()`, and `ggsave()` so previewed diagnostics always describe the exact saved file.
4. **Save source provenance alongside the PDF**: write out `export_ggchord_layout()$geometry$zoom_regions` (or `data_report()`) when preparing supplementary materials so reviewers can verify every magnified window and filtered interval without rerunning the whole pipeline.
