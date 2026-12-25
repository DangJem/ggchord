A Sankey view feels cramped or effortlessly airy depending on four physical spacing controls: **`column_gap`** (corridor width separating mirrored banks inside `coord_sankey()`), **`curvature`** (gentle uniform arc bend along both rails inside `coord_sankey()`), **`gap`** (spacing between sequences inside each bank via `layout_sequences()`), and **`group_gap`** (extra clade separation paired with `seq_groups()` inside `layout_sequences()`). All spacing parameters operate in **physical millimetres (`mm`)**, meaning proportions stay stable across PNG, PDF, and SVG exports.

## Tune the central flow corridor with `column_gap` {#column-gap}

Inside `coord_sankey()`, **`column_gap`** accepts one positive scalar measured in **millimetres (`mm`)** (computed automatically when left `NULL`). Compare `column_gap = 14 mm`, `28 mm`, and `46 mm` side by side on the exact same two-sequence comparison:

{{example:sankey-column-gap}}

Read the visual trade-off across all three corridor widths immediately:

1. **Tight corridor (`14 mm`, left):** Saves horizontal space inside narrow single-column journal panels or dense comparison grids, yet forces diagonal matches (`A → B`) into steep vertical curves that squeeze closely together near the center.
2. **Balanced corridor (`28 mm`, middle):** Keeps both parallel homology ribbons smoothly separated from exit to landing with clear S-curves that guide the eye effortlessly from `A` on the query bank down to `B` on the subject bank.
3. **Wide corridor (`46 mm`, right):** Delivers maximum breathing room for crossing hits, self-links, directional arrowheads (`tip = "to"`), and translucent overlays (`alpha = 0.45–0.55`). In full-page four-genome flagship figures such as `case-sankey.R` (`12 × 16 in`), widening `column_gap = 145` gives 10 crossing ribbons plenty of room to fan out cleanly while outer CDS labels stay parked outside both banks.

Remember one practical canvas limit when setting `column_gap`: **the physical corridor width plus both mirrored outer label margins must fit inside your export panel width!** On a `10 in` three-panel grid (each sub-panel roughly `84 mm` wide), setting `column_gap = 80 mm` leaves almost zero margin for the mirrored labels and stops loudly with an unplaced-annotation error—sizing `column_gap` proportionally to panel width (`14–46 mm` in multi-panel grids, `45–70 mm` on single `8 in` figures, `120–150 mm` on `12 in` flagships) prevents that collision completely.

## Gently curve both mirrored columns with `curvature` {#curvature}

Standard Sankey diagrams use dead-straight rails (`curvature = 0`). Yet when you want a more sculpted, flowing silhouette—or wish to separate parallel flows subtly around crowded outer flank annotations—**`coord_sankey(curvature = ...)`** bends both mirrored columns smoothly along matching arcs while rotating automatic tick labels to match the visible tangent at every position! Compare `curvature = -0.22`, `0`, and `0.22` side by side:

{{example:sankey-curvature-spectrum}}

Examine how cleanly `ggchord` handles curved Sankey geometry across all three panels:

- **Left (`curvature = -0.22`):** Both mirrored columns bow gracefully outward-left (concave along the query side facing the corridor), opening extra curve radius inside the diagonal ribbons while keeping every tick label (`1`, `100`, `90`) aligned perpendicularly to the rail tangent.
- **Middle (`curvature = 0`):** Strictly straight vertical rulers maximize effortless horizontal tick reading across opposite columns—ideal when readers need to compare exact base coordinates side by side.
- **Right (`curvature = 0.22`):** Both columns bow symmetrically rightward, creating a crisp dynamic rhythm across the central corridor. Notice that ribbons automatically re-anchor flush against the curved rail boundary with zero gaps or overhangs!

Keep `curvature` modest in scientific publications (**`-0.20` to `0.20`**): steeper bends shrink horizontal clearance near either top or bottom ends when `column_gap` is tight and slow down vertical base-position scanning. Remember also that `coord_sankey(curvature = ...)` bends the **mirrored sequence rails themselves**—unlike `geom_link_ribbon(curvature = ...)`, which adjusts only the **bezier bend of connecting ribbons** between straight rails.

## Group sequences into clades with `layout_sequences(gap, group_gap)` {#groups}

When four viral genomes fall into two biological lineages (**Clade A**: `A1`, `A2`; **Clade B**: `B1`, `B2`), equal vertical spacing implies every gap carries equal evolutionary distance. Pairing **`group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B"))`** with compact intra-group **`gap = 6`** and wider inter-group **`group_gap = 22`** turns blank vertical margin directly into phylogenetic structure on **both** mirrored banks simultaneously:

{{example:sankey-groups-gap}}

Verify three clean design properties of `seq_groups()` inside `coord_sankey()`:

1. **Both columns mirror group spacing strictly identically:** Because `A1`/`A2` stay tight (`6 mm`) while `A2`/`B1` separate widely (`22 mm`) on both query and subject banks, horizontal self-links stay aligned directly across the corridor.
2. **Clade-level `colour` reinforces visual grouping:** Mapping `aes(colour = clade)` on `geom_seq_arrow()` unifies `A1`/`A2` in teal and `B1`/`B2` in terracotta so readers spot intra-clade versus inter-clade flows instantaneously.
3. **Inter-group `gap` also protects stacked tracks:** Whenever attaching quantitative tracks (`layout_track()`) onto a Sankey view (covered in `3.5.10`), increasing `layout_sequences(gap = 18–22)` stops one sequence's outer track axis (`"GC%"` or `"CDS cov"`) from bumping straight into the sequence immediately below it.

## Exact ownership table for Sankey spacing controls {#spacing-table}

| Control | Owning function | Unit | Applies to |
| --- | --- | :---: | --- |
| `column_gap` | `coord_sankey()` | Positive scalar (`mm`) | Corridor between mirrored query and subject banks |
| `curvature` | `coord_sankey()` | Signed numeric scalar | Uniform arc bend on both mirrored rails |
| `gap` | `layout_sequences()` | `mm` (scalar or named vector) | Vertical spacing between neighbouring sequences inside each bank |
| `group_by`, `group_gap` | `layout_sequences()` | `seq_groups(...)` / `mm` | Extra spacing strictly between clade groups |
| `segment_gap` | *Not supported on `coord_sankey()`* | — | Multi-segment rows belong to `coord_collinear()` |

## Sizing guide across figure widths {#sizing-guide}

As a reliable starting rule, reserve roughly **one third of total panel width** for `column_gap` on a vertical `axis = "y"` figure with labels on both outer flanks (`~35–45 mm` on a `160 mm` figure; `~120–145 mm` on a `300 mm` flagship). If you attach **outer gene descriptions (`case-sankey.R`)** or **quantitative tracks (`layout_track()`)**, keep `column_gap` modest enough that both outer columns still retain `25–35%` margin each!

## Troubleshooting crowded corridors and overlapping tracks {#spacing-troubleshoot}

- **Error `annotation request(s) unplaced (canvas_boundary)`:** Your `column_gap` is too wide for the export canvas width (leaving no room for mirrored labels). Lower `column_gap` or widen `ggsave(..., width = ...)`.
- **Error `Tracks on different display rows overlap`:** Raise `layout_sequences(gap = ...)` (e.g., from `12` to `20 mm`) or slim down track `thickness` and `gap` inside `layout_track()`.
- **Error `Unsupported layout parameter for sankey: segment_gap`:** Remove `segment_gap` when switching from `coord_collinear()` to `coord_sankey()`; each window row becomes its own mirrored sequence slot.
- **Steep ribbons pinch into narrow bands across a tight gap:** Widen `column_gap` slightly (`+10` to `+20 mm`) or switch to `axis = "x"` if your canvas is wider than it is tall.
- **Tick labels collide on strongly curved rails (`|curvature| > 0.30`):** Reduce `|curvature|` to `0.10–0.20` and inspect `orientation = "parallel"` vs. `"perpendicular"` (covered in `3.5.4`).

## Understanding how `column_gap`, `curvature`, and `alpha` interact in dense views {#dense-corridor}

When a four-genome comparison displays `10–25` intersecting ribbons across the central corridor, widening `column_gap` does more than make S-curves prettier—it **separates crossing angles visually so readers trace individual trajectories accurately**. In a narrow `18 mm` corridor, two crossing homology bands overlap along almost half of their diagonal span, turning semi-transparent colours muddy. In a generous `60–145 mm` corridor (paired with `alpha = 0.33–0.50` and fine `0.25–0.30 mm` borders), each crossing shrinks to a crisp compact diamond intersection, keeping both underlying alignments individually traceable from exit to landing!

## Combining curved rails (`curvature`) with `avoid = "smooth"` and tracks {#curved-rails-notes}

Because `ggchord` projects ribbons, coding arrows, ticks, and quantitative tracks through the exact same curved frame (`ggchord_sankey_points()`), setting a gentle `coord_sankey(curvature = 0.12)` leaves **zero misalignment** between curved spines and attached layers: tracks hug the curved edge seamlessly, `geom_gene()` arrows follow the local tangent smoothly, and `geom_link_ribbon(avoid = "smooth")` carves clean collars relative to the curved rail normal. Before finalizing any curved Sankey figure for print, always inspect both outer flanks at full PDF zoom to confirm that curved endpoints (`pos = 1` and `pos = L`) still leave comfortable whitespace next to titles, track Y axes, and adjacent sequence labels.

## When to prefer separate `gap` values inside one bank {#per-seq-gap}

Remember that `layout_sequences(gap = ...)` accepts **either one uniform scalar (`mm`) or a named vector keyed by `seq_id`** when one specific boundary needs extra breathing room—for instance, giving an extra `24 mm` gap solely below a chromosome loaded with a tall GC% track while leaving unannotated companion contigs cleanly spaced at `8 mm`. Always key multi-value `gap` vectors by exact `seq_id` so reordering `order` later never moves the wide cushion to the wrong boundary.

## Reading spacing accurately on horizontal `axis = "x"` strips {#horizontal-spacing-note}

When switching to `axis = "x"`, remember that every spacing term rotates `90°` cleanly with the layout: `column_gap` controls the **vertical** corridor height between the top query row and bottom subject row, while `layout_sequences(gap = ...)` and `group_gap` control the **horizontal** gaps between consecutive sequences inside each row. Because horizontal labels sit above and below rather than left and right, you can often use a much trimmer `column_gap` (`24–34 mm`) on landscape slide decks without sacrificing S-curve readability.

## Checking aspect ratio when combining `group_gap` with `column_gap` {#group-ratio}

Whenever adding clade gaps (`group_gap = 22 mm`) between lineages inside a four-sequence Sankey column, remember that the **total column height grows by every inserted gap**. Keeping a quick mental check—`height >= sum(rail_heights) + sum(gaps) + top/bottom margins`—prevents crowded top titles and bottom legends immediately on the very first export.
