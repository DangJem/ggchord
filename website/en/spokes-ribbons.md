Connecting ribbons carry the primary scientific story of any spokes plot. Unlike horizontal `coord_collinear()` panels—where vertical bands connect flat parallel rows—a `coord_spokes()` star must route ribbons across angular wedges ranging from tight `45°` neighbouring sectors to straight-across `180°` opposite spokes. Mastering **`avoid = "smooth"`**, **`route = "curve"` vs. `"straight"`**, **endpoint gradients and directional tips**, and **point-to-point `geom_link_line()`** ensures every homology relation stays crisp, readable, and geometrically honest.

## Carve smooth pockets around spoke features with `avoid = "smooth"` {#avoid}

When a wide ribbon meets a spoke that also carries CDS arrows on the same flank, default rendering (`avoid = "none"`) paints the semi-transparent band directly across the gene arrow, washing out its strand colour and obscuring gene boundaries. Switching to **`geom_link_ribbon(..., avoid = "smooth")`** detects the collision against the spoke annotation and carves a smooth white pocket cleanly around the gene polygon:

{{example:spokes-ribbon-avoid}}

Compare both panels carefully around spoke **B** (`pos 32–48`):

- **Left (`avoid = "none"`):** The teal homology band washes straight over the red plus-strand CDS arrow, muting its hue to dull brown and blending its pointed head into the ribbon boundary.
- **Right (`avoid = "smooth"`):** The ribbon boundary pulls cleanly back along a curved collar around the red CDS arrow, leaving both the full homology span on the ruler (`15..70`) and the vivid red coding arrow completely unobstructed.

Keep one important layering habit in mind: **always check visual draw order alongside `avoid = "smooth"`**. Placing `geom_link_ribbon()` before `geom_seq_arrow()` and `geom_gene()` guarantees crisp dark backbone strokes and vivid gene outlines sit on top of the ribbon interior even when `alpha` is high. Note also that `avoid_strength` (default `0.5`) tunes how generously the carved collar bends away from obstacles when ribbons are particularly crowded; on sparse three-spoke figures, the default `0.5` delivers clean textbook geometry immediately.

## Why `route = "curve"` is essential for opposite spokes {#routes}

One of the most surprising geometric failures on `coord_spokes()` happens when a ribbon joins two spokes positioned **`180°` opposite** each other (`S1 ↔ S3` or `S2 ↔ S4` on a symmetric four-spoke cross). Compare **`route = "curve"`**, **`route = "straight"`**, and **`route = "curve", avoid = "smooth"`** across the identical four-spoke cross:

{{example:spokes-ribbon-routes}}

Look straight at the **middle panel** (`route = "straight"`)—every novice hits this trap once:

- **Left (`route = "curve"`):** Both opposite pairs (`S1 ↔ S3` and `S2 ↔ S4`) sweep smoothly outside the hub along clean circular arcs, displaying their full `30 bp` width continuously from endpoint to endpoint.
- **Middle (`route = "straight"`):** Because `S1` and `S3` lie along the exact same straight geometric line through the hub, a straight ribbon connecting `S1 25–55` to `S3 25–55` **collapses completely edge-on to a razor-thin dashed line!** The homology band becomes invisible even though the data table is 100% valid.
- **Right (`avoid = "smooth"`):** Combining `route = "curve"` with `avoid = "smooth"` preserves full band width across every opposite pair while smoothing contours past intervening obstacles and spoke features. (Notice also that the bare `S2` and `S3` tip labels sit inside the grey sweeping arcs because `offset_along = 5` is small relative to those curved routes; in production figures, push tip labels further outward with `offset_along` or anchor them laterally.)

Remember one strict view boundary too: **`coord_spokes()` supports `route = "curve"` and `route = "straight"`—not `route = "shared"`** (which belongs to `coord_chord()` / multi-ring routing). Calling `route = "shared"` on a spokes star stops explicitly telling you to switch back to `route = "curve"`.

## Encode direction with endpoint gradients and pointed tips {#gradient-tips}

When comparing a **query reference (`Source`)** against downstream targets (`Target_1`, `Target_2`), a solid-coloured ribbon conveys interval pairing but hides which sequence served as the query origin. Combining **`fill_mode = "endpoint"`** (`fill_from` → `fill_to`) with **`tip = "to"`** and **`tip_length = 3.0`** turns every ribbon into a directed, smoothly shaded flow arrow radiating from `Source` outward to each target:

{{example:spokes-ribbon-gradient-tips}}

Notice three clean styling choices that prevent endpoint gradients from looking garish:

1. **Restrained two-hue gradient:** Moving from slate blue (`#2A6B8F`) at `Source` to muted terracotta (`#C97C4B`) at both targets creates an unmistakable directional cue without rainbow noise.
2. **Modest arrowhead length:** `tip_length = 3.0` (`mm`) sharpens the landing edge of each ribbon without trimming away visible tick contact—overly long arrowheads (`> 8 mm`) on short ribbons distort apparent match width.
3. **Reserving `fill_mode = "endpoint"` for fixed palettes:** Because `fill_mode = "endpoint"` interpolates between `fill_from` and `fill_to`, avoid simultaneously mapping `aes(fill = identity_pct)` on the exact same layer; pick either quantitative identity shading or source-to-target directional shading so the legend stays unambiguous.

## Connect exact single-base positions with `geom_link_line()` {#point-links}

Ribbons excel for homologous intervals (`start`..`end`), but catalytic residues, SNP pairs, recombination breakpoints, or conserved motif anchors occur at **single coordinates (`pos`, `pos2`)**. Use **`geom_link_line()`** with `route = "curve"` and an optional `grid::arrow()` head to connect exact point pairs cleanly across wedges while colouring lines by `pair_type`:

{{example:spokes-point-links}}

Verify the canonical column names used by point links: **never pass `start`/`end` to `geom_link_line()`** when drawing point anchors—map **`seq_id` + `pos`** on the first spoke and **`seq_id2` + `pos2`** on the second spoke. Setting `route = "curve"` ensures even point-to-point arrows linking `180°` opposite spokes curve visibly around the hub instead of disappearing straight through the center axis.

## Complete reference of spokes link controls {#ribbon-table}

| Parameter | Function | Key options / defaults | Role on `coord_spokes()` |
| --- | --- | --- | --- |
| `route` | `geom_link_ribbon()`, `geom_link_line()` | `"curve"` (default), `"straight"` | Opposite `180°` spokes require `"curve"` |
| `avoid` | `geom_link_ribbon()` | `"none"` (default), `"smooth"` | Carves smooth white pocket around spoke features |
| `avoid_strength` | `geom_link_ribbon()` | Numeric scalar (default `0.5`) | Tunes pocket setback around nearby obstacles |
| `fill_mode`, `fill_from`, `fill_to` | `geom_link_ribbon()` | `"solid"` (default), `"endpoint"` | Smooth colour gradient from source end to target end |
| `tip`, `tip_length` | `geom_link_ribbon()` | `"none"` (default), `"to"`, `"from"`, `"both"` / `mm` | Adds directional pointed end to ribbon contour |
| `gap` | `geom_link_ribbon()` | Numeric `mm` (default `0.4`) | Subtle visual breathing gap from axis line |
| `arrow` | `geom_link_line()` | `grid::arrow(...)` | Pointed tip for directed single-base links |

## Troubleshooting invisible, colliding, or rejected spokes ribbons {#ribbon-troubleshoot}

- **A ribbon linking opposite spokes vanishes into a thin line:** Switch `route = "straight"` to **`route = "curve"`**; collinear `180°` spokes flatten straight ribbons edge-on across the hub.
- **Error stating `route = 'shared' is unsupported`:** `coord_spokes()` supports only `"curve"` and `"straight"`; switch back to `"curve"` (optionally paired with `avoid = "smooth"`).
- **Semi-transparent ribbons obscure red/blue CDS arrows on a spoke:** Enable `avoid = "smooth"` on `geom_link_ribbon()` and place `geom_gene()` *after* the ribbon layer so gene outlines stay crisp.
- **No ribbons appear after swapping to `geom_link_line()`:** Check that `aes()` maps `pos` and `pos2` (single-base point coordinates) rather than interval columns `start`/`end`/`start2`/`end2`.

## Tuning ribbon curvature, transparency, and border weight in dense stars {#ribbon-polish}

Once a four- to six-spoke comparison climbs past `10–15` homology ribbons, three restrained styling parameters separate a readable network from opaque coloured soup:

1. **Moderate fill transparency (`alpha = 0.42–0.52`):** Lowering `alpha` below `0.55` lets readers visually track where a bright yellow `98%` conserved band passes over a teal `82%` ancestral ribbon without burying the weaker match entirely.
2. **Fine, low-contrast outline strokes (`linewidth = 0.25–0.32`, muted `#3F695D` or `grey40`):** Crisp thin borders preserve exact edge geometry along every interval endpoint (`start`, `end`) even when two overlapping ribbons share almost identical fill hues.
3. **Balanced `bulge` and `curvature` for concentric arcs:** In the four-genome flagship case (`case-radial.R`), setting `curvature = 0.86` and `bulge = 0.20` lets outer neighbouring arcs sweep broadly enough around the star that `across` ribbons remain distinct from `neighbour` wedges. Test `bulge` gently (`0.10–0.25`)—extreme values fling curves outward toward sequence labels!

## Reading strand evidence honestly on `coord_spokes()` {#strand-honesty}

Always carry `strand` and `strand2` (or explicit relative `direction`) straight from `read_blast()` into `geom_link_ribbon()` whenever comparing genomic alignments. Keeping strand columns mapped preserves authentic directional evidence inside the prepared link object, allows `suggest_sequence_layout()` to propose accurate `-1` flips for inverted viral genomes, and guarantees seamless portability if you later swap `coord_spokes()` for `coord_collinear()` or `coord_chord()` on the exact same plot expression. Remember: **never fabricate `strand2 = "+"` just to silence missing-value checks**—leave genuinely unstranded annotations as `"."` so downstream readers and automated diagnostics distinguish verified polarity from unknown orientation.

## Comparing `neighbour` versus `across` ribbons visually {#route-encoding}

When a symmetric star contains both adjacent links (distance `1`, or `N - 1` wrapping from the last spoke back to the first) and interior links crossing past intervening spokes (distance `>= 2`), consider borrowing the flagship pattern from `case-radial.R`: **compute `route_class` directly from spoke order index and map it to `linetype` (`solid` vs. `dashed`)**, while keeping `fill` dedicated strictly to quantitative nucleotide identity. That dual channel immediately prevents readers from misreading a dashed hub-crossing match as a local hit on the intervening spoke it passes behind.
