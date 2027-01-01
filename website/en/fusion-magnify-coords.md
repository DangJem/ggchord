Zooming tightly onto a target region often cuts off neighboring flanking genes that readers need for genomic context. On the other hand, enlarging the highlight box itself misleads readers about which bases actually triggered the zoom. `fusion_magnify_auto()` cleanly separates **the highlighted region of interest** (`region`) from **the displayed context window** (`expand`), lets you customize the derived plot through a `detail` editor callback, and supports switching coordinate systems via `detail_coord` — including zooming multiple rows at once.

## Add flanking context with `expand` while keeping the highlight exact {#padding}

The `expand` parameter accepts a single nonnegative integer expressed in **source coordinate units** (`bp` or `aa`). Adding `expand = 120` pads both ends of the derived detail window by 120 bp — clamped safely to the parent panel's visible boundaries — **without enlarging the red overview highlight**, which remains locked to `340–490 bp`. Whenever either padded edge hits the end of the source sequence, `export_ggchord_layout()` records `window_status = "expand_clipped"` so you always know whether requested context was truncated.

In the example below, `connector = "border"` and `linetype = "dashed"` send crisp dotted envelope lines straight from the `340–490 bp` highlight to the outer corners of the expanded `220–610 bp` detail panel, while the `detail` callback updates the derived panel's title without touching any registered source coordinates.

{{example:fusion-magnify-padding}}

Notice how informative the visual hierarchy is: the reader spots the red core interval on the full genome (`340–490 bp`), follows the dashed frame down into a wider neighbourhood (`220–610 bp`), and immediately sees the flanking forward and reverse coding arrows on either side of the highlighted gene.

## Edit the derived plot safely with `detail = function(p) ...` {#editor}

In `fusion_magnify_auto()`, `detail` must be a function taking the automatically derived plot `p` and returning a modified plot. Typical safe edits include adding titles/captions (`labs()`), adjusting axis breaks (`scale_seq_continuous()`), hiding redundant legends (`theme(legend.position = "none")`), tweaking margins, or appending theme tweaks. However, `fusion_magnify_auto()` validates that your callback preserves the derived reference data, `Coord`, `FacetNull`, and window layout: trying to swap coordinates inside `detail` or replace `p$data` stops immediately with an explicit error so the magnification bridge can never silently drift away from its source.

If you pass `detail` or an explicit `detail_coord` while `level = "auto"`, Fusion automatically selects the **Feature** contract (`effective_level = "feature"`) rather than attempting to switch into character tiles unexpectedly.

## Switch coordinate systems with `detail_coord` and multi-row `region` {#coords}

`detail_coord` accepts any sequence-path coordinate system: `coord_collinear()` (default), `coord_chord()`, `coord_circular()`, or `coord_spokes()`. That means you can inspect two homologous intervals from a `coord_chord()` overview inside a `coord_spokes()` detail panel simply by passing a two-row `region` data frame and `detail_coord = coord_spokes(start_angle = 90, inner_radius = 0.25, fit = "labels")`.

{{example:fusion-magnify-coords}}

Look at the two green magnification cones flowing straight down from the chord arc to the horizontal spokes windows below: rotating `coord_spokes()` to `start_angle = 90` lines sequence `A` under the left arc and sequence `B` under the right arc so neither cone crosses the other. Passing `theme(legend.position = "none")` inside the `detail` callback suppresses the duplicate `seq_id` legend on the detail panel while keeping the overview legend intact on the right.

Note three deliberate coordinate guardrails in `fusion_magnify_auto()`:
1. **Repeated windows of the same sequence**: when `region` contains two rows sharing the same `seq_id`, `detail_coord` must be `coord_collinear()`, because non-collinear layouts require unique reference copies per arc.
2. **Circular detail**: `detail_coord = coord_circular()` is permitted only when `region` selects a single complete reference (`1..L`), because a partial linear window does not close into a truthful circle.
3. **Splitting across a circular origin**: a magnification window cannot wrap across `L -> 1` in a single row — split cross-origin highlights into two rows inside `region` (one ending at `L`, one starting at `1`).

## Choose `level = "auto"`, `"feature"`, or `"residue"` {#levels}

The `level` parameter governs whether `fusion_magnify_auto()` derives a sequence-feature view or real base/amino-acid character tiles:

| `level` value | Behavior | When to use |
| --- | --- | --- |
| `"auto"` (default) | Uses residue tiles only if real source-mapped characters exist **and** glyphs fit physically inside the allocated panel rectangle; otherwise derives Feature detail | General zooming where short windows may upgrade to bases automatically |
| `"feature"` | Always derives a Feature sequence window (even when bases are attached) | Locus-scale zooms displaying gene arrows and flanking context |
| `"residue"` | Forces real character tiles; stops immediately if no verified character source exists or if `detail_coord` was explicitly supplied | Publication base-pair or amino-acid motif zooms |

You can inspect which level was actually chosen — and why (`"glyphs_fit"`, `"glyphs_do_not_fit"`, `"explicit_feature"`, `"feature_editor_or_coord"`, etc.) — inside `export_ggchord_layout(...)$geometry$zoom_regions`, removing all guesswork from automated multi-scale scripts.


## How layout fields and visual scales are inherited across coordinates {#inheritance}

When `detail_coord` switches from one coordinate family to another — for example, `coord_chord()` into `coord_spokes()` or `coord_circular()` into `coord_collinear()` — `ggchord_magnify_derive()` copies only the layout fields that remain geometrically compatible with the destination coordinate:
- **Same coordinate class**: `coord_circular()` keeps `gap` and `radius`; `coord_spokes()` keeps `inner_radius` and `curvature`; `coord_collinear()` keeps `gap`, `align`, and `curvature`; `coord_chord()` keeps `gap`, `radius`, and `curvature`.
- **Cross-coordinate switch**: incompatible fields (such as chord `radius` inside a linear collinear detail) are intentionally omitted and logged in `omitted_layout` so the target coordinate computes clean defaults instead of misinterpreting degrees as linear units.

For visual aesthetics (`fill`, `colour`, `alpha`, `linewidth`, `linetype`, `shape`, `size`, `stroke`, `fill_from`, `fill_to`), `ggchord_magnify_inherit_scales()` freezes the parent's trained domain via `ggchord_fusion_freeze_scale()` and attaches it to every unchanged layer in the detail view. That guarantees a gene coloured blue for `"+"` strand on the overview stays the exact same blue inside the zoomed window — even if the zoomed window happens to contain only `"+"` genes and zero `"-"` genes!

## What counts as a forbidden edit inside `detail = function(p) ...` {#forbidden-edits}

To protect source integrity, `fusion_magnify_auto()` compares five invariants immediately before and after invoking your `detail` callback:
1. Plot type stays a valid sequence-path `ggchord` plot (or registered `ggchord_grid_plot` for residue level).
2. `detail$facet` remains `FacetNull`.
3. `detail$coordinates` remains identical to the requested `detail_coord`.
4. `detail$ggchord$data` (underlying reference metadata) remains untouched.
5. `detail$ggchord$sequence_layout` (window start/end/order) remains unchanged.

Safe customizations include `labs()`, `theme()`, `guides()`, `scale_seq_continuous()` (for custom tick breaks/labels), and overriding a visual scale with `scale_fill_manual()` or `scale_for()`. Whenever you need to introduce a different `Coord`, facet by group, or swap in a filtered gene data frame, switch to `fusion_magnify_manual()` so the new plot declares its own explicit contract.

## Handling multi-window `region` tables and `domain_type` mismatches {#multi-window}

When passing a multi-row `region` table to `fusion_magnify_auto()`, include an optional `domain_type` column (`"cell"` or `"point"`) whenever your pipeline handles both discrete and continuous references. Fusion verifies that every row's declared domain matches the source sequence's registered domain and stops immediately on mismatch (`region domain_type differs from the source reference`). If you omit `to_instance`, derived detail windows automatically receive `"window-1"`, `"window-2"`, and so on; supplying explicit `to_instance` names (e.g., `c("locus_A", "locus_B")`) makes axis labels and export tables far easier to read.

Also remember that when `expand` pushes one end below `1` or past `L`, Fusion clips safely at the visible boundary and sets `expand_clipped = TRUE` rather than throwing an error — making `expand` safe to use in automated batch pipelines across genes sitting near genome starts or ends.


## Practical workflow for tuning multi-window zooms {#tuning-multi}

When zooming two or more homologous loci across different sequences at once, build the figure iteratively in three fast steps:
1. **Verify exact source bounds first**: inspect `region` (and optional `expand` values) against sequence lengths before worrying about aesthetics or label placement; check `window_status` in `export_ggchord_layout()` to catch any unintended boundary clipping.
2. **Eliminate crossing cones with orientation and `start_angle`**: as shown in the `coord_chord()` → `coord_spokes()` example above, rotating `coord_spokes(start_angle = 90)` or flipping sequence `order` inside `layout_sequences()` untangles magnification cones visually without ever altering biological coordinates.
3. **Polish shared vs. hidden legends last**: apply `theme(legend.position = "none")` inside the `detail` callback whenever the derived view merely mirrors colour categories already explained by the overview legend, freeing extra width for rulers and gene arrows.

Keeping that sequence — coordinates first, crossing geometry second, legend polish last — stops you from chasing cosmetic tweaks on a misaligned window. Also remember that `expand` operates uniformly across every row of a multi-row `region` table; if two loci require asymmetric flanking widths (say, 100 bp upstream of a promoter and 400 bp downstream across an operon), simply adjust `start` and `end` explicitly in `fusion_magnify_manual()`.
