A spokes plot looks effortless when its central opening breathes, its axes stay uncluttered, and the reader's eye lands immediately on the focal reference genome. Three visual controls govern that silhouette directly: **`inner_radius`** (hub clearance inside `coord_spokes()`), **`curvature`** (gentle uniform arc bending inside `coord_spokes()`), and **per-sequence `thickness`** (emphasizing a focal lineage with `geom_seq(shape = "band")`). Tuning these three knobs carefully solves nearly every crowded-center and weak-hierarchy problem without changing a single coordinate.

## Open the central hub with `inner_radius` {#hub}

By default, `coord_spokes()` opens a small central opening of **`inner_radius = 0.12`** (a single scalar strictly in `[0, 1)`). That modest clearance works for three short sequences with few links, but when four to six genomes carry tracks, `pos = 1` ticks, or wide homology ribbons near their origins, `0.12` leaves almost no breathing room at the center. Compare `inner_radius = 0.08`, `0.24`, and `0.42` side by side on the same four-spoke star:

{{example:spokes-hub-sizes}}

Watch three geometric trade-offs shift as `inner_radius` climbs from `0.08` to `0.42`:

1. **Origin clearance versus spoke length:** Every unit you add to `inner_radius` removes radial space available for the spoke rulers (`1 - inner_radius`). At `inner_radius = 0.08`, the four `pos = 1` arrowheads nearly pinch into one tight knot; at `0.24`, each origin separates cleanly and ribbon arcs sweep smoothly across broad wedges; at `0.42`, the hub dominates the figure while the rulers shrink noticeably shorter.
2. **Minimum inner arc radius for tracks and ticks:** Negative-side tracks (`layout_track(side = "negative")`) and tick labels positioned near `pos = 1` consume physical millimetres laterally near the hub. Increasing `inner_radius` to `0.25–0.30` prevents neighbouring sequences' inner track axes from colliding at the center.
3. **Matching `inner_radius` to spoke count:** With `2–3` spokes, `0.12–0.22` keeps rulers long and dramatic. With `4–5` spokes carrying ribbons and CDS arrows, `0.24–0.30` is the reliable sweet spot (the four-genome flagship case uses `0.27`). With `6+` spokes, push to `0.32–0.40` or switch to `coord_chord()`, where the entire interior circle is available for links.

Note one important type rule: **`inner_radius` accepts only a single numeric scalar in `[0, 1)`**. Passing a per-sequence vector (as you might for `thickness` or `orientation`) throws an explicit error because all radiating spokes share one common circular hub geometry.

## Gently curve radiating spokes with `curvature` {#curvature}

Classic spokes plots use dead-straight rulers (`curvature = 0`). Yet when ribbons converge densely between neighbouring spokes, or when you want a pinwheel silhouette that separates incoming and outgoing arcs visually, **`coord_spokes(curvature = ...)`** bends every spoke smoothly along a circular arc while keeping tick spacing strictly linear along arc length. Compare `curvature = -0.25`, `0`, and `0.25` side by side:

{{example:spokes-curvature-spectrum}}

Examine how the sign of `curvature` changes spoke bending across all three panels:

- **Left (`curvature = -0.25`):** Every spoke bows gently in one direction around the hub, sweeping its outer tip trailing behind the tangent line and opening extra concave space on one side of each wedge.
- **Middle (`curvature = 0`):** Every spoke stays strictly straight from hub (`pos = 1`) to tip (`pos = L`), maximizing ease of visual alignment for readers comparing linear tick positions across multiple genomes.
- **Right (`curvature = 0.25`):** Every spoke curves symmetrically in the opposite direction, giving the star a crisp clockwise pinwheel flow that keeps outward-moving ribbons curving naturally away from the opposite spoke's midpoint.

Keep `curvature` disciplined for scientific clarity: small magnitudes between **`-0.20` and `0.20`** soften harsh radial junctions without sacrificing readability, whereas extreme bending above `|0.35|` makes adjacent rulers curl too close to neighbouring wedges and slows tick reading. Remember too that **`curvature` bends axes equally across every spoke**—it accepts a single signed scalar, never a per-sequence vector. Also distinguish `coord_spokes(curvature = ...)` (which bends the **sequence backbones themselves**) from `geom_link_ribbon(curvature = ...)` (which tunes only how sharply the **connecting ribbons** bulge across the wedge between two straight spokes).

## Highlight a focal lineage using named `thickness` {#focal}

In a one-versus-many study comparing one newly sequenced isolate (`Focal`) against three reference lineages (`Ref1`, `Ref2`, `Ref3`), every thin `geom_seq_arrow()` line looks equally important at first glance. Swapping the backbone to **`geom_seq(shape = "band", thickness = ...)`** lets you promote the focal genome visually using a **named vector keyed by `seq_id`**—leaving every reference clean and restrained at `1.6 mm` while anchoring the reader's eye on `Focal` at `4.2 mm`:

{{example:spokes-focal-thickness}}

Notice three clean design principles at work in this single figure:

1. **Named vectors guard against reordering bugs:** Writing `thickness = c(Focal = 4.2, Ref1 = 1.6, Ref2 = 1.6, Ref3 = 1.6)` guarantees `Focal` retains its bold silhouette even if you change `layout_sequences(order = ...)`. An unnamed numeric vector would bind `4.2` to slot 1 silently.
2. **Physical millimetres remain stable across export widths:** Because `thickness` on `geom_seq(shape = "band")` is measured in **millimetres (`mm`)**, a `4.2 mm` focal bar prints identically thick in a single-column figure or a full-page PDF—unlike raw axis units that stretch disproportionately with plot size.
3. **Pair wider bands with `avoid = "smooth"`:** Thicker backbone bands encroach slightly farther into the wedge interior, so enabling `avoid = "smooth"` on `geom_link_ribbon()` keeps ribbon ends cleanly framed around the band borders rather than washing over the dark grey stroke.

## Interaction among `inner_radius`, `curvature`, and focal `thickness` {#interactions}

Before adjusting all three parameters simultaneously, verify how they affect one another on the real canvas:

| Parameter | Owning function | Accepted input | Primary effect | Secondary impact to watch |
| --- | --- | --- | --- | --- |
| `inner_radius` | `coord_spokes()` | Single scalar in `[0, 1)` (default `0.12`) | Opens central hub space | Shrinks radial ruler span `(1 - inner_radius)` |
| `curvature` | `coord_spokes()` | Single signed numeric scalar (default `0`) | Bends all spoke backbones equally | Large curvature narrows wedge tips and shifts label angles |
| `thickness` | `geom_seq(shape = "band")` | Scalar or named `mm` vector keyed by `seq_id` | Sets physical band width per spoke | Very thick bands reduce usable track/CDS clearance if `offset` stays small |
| `fit`, `clip` | `coord_spokes()` | `"geometry"` / `"labels"`, `"on"` / `"off"` | Expands outer canvas margin | Essential whenever `curvature != 0` shifts tips outward laterally |

One subtle pitfall occurs when combining `curvature != 0` with `geom_seq_label(anchor = "end")`: because a curved spoke ends at a slightly different tangent angle than a straight spoke from the same `start_angle`, horizontal tip labels can tilt closer to the margin than expected. Always inspect a rendered preview after modifying `curvature` and keep `fit = "labels", clip = "off"` active.

## Choosing hub and curvature settings for real publication studies {#presets}

For routine exploratory comparisons of `3–4` phage genomes, stick to **`inner_radius = 0.24`, `curvature = 0`**—straight rulers give the fastest, most honest visual read. When moving to a publication figure containing **outer quantitative tracks (`layout_track()`), gene lanes on both strands, and dense CDS labels**, raise `inner_radius` to `0.27–0.32` so inner tick labels and negative-side track axes sit cleanly apart. Introduce gentle bending (`curvature = 0.10–0.15`) selectively when grouped clades (`group_gap`) benefit from a flowing arc silhouette, as demonstrated later in `3.4.9`.

## Quick troubleshooting for hub and curvature issues {#troubleshoot}

- **Inner tick labels (`1`) or negative-side tracks collide near the center:** Raise `inner_radius` from `0.12` to `0.26–0.32` first before shrinking font sizes.
- **Error saying `inner_radius` must be a single number in `[0, 1)`:** Supply a scalar (`0.25`), never a vector or a value `>= 1` or `< 0`.
- **Confusing backbone bend with ribbon bend:** Set `curvature` inside `coord_spokes()` to bend the **spokes**; set `curvature` inside `geom_link_ribbon()` to bend the **ribbons** connecting them.
- **Focal band looks identical to references after rearranging `order`:** Check that `thickness` is named by exact `seq_id` rather than passed positionally as an unnamed vector.

## Comparing hub geometry against `coord_chord()` and `coord_circular()` {#polar-hub-compare}

New users frequently wonder why an `inner_radius` that looks generous on a chord ring feels cramped on a spokes star. In `coord_chord()` and `coord_circular()`, `radius` defines the **outer ring circumference** where every sequence arc sits, and links fill the entire circular interior inside that ring. In `coord_spokes()`, **`inner_radius` defines the central hole where all `pos = 1` origins begin**, while the radial band from `inner_radius` to `1.0` holds every base-pair ruler, CDS arrow, and outer track! Consequently, choosing `inner_radius = 0.27` on a spokes plot leaves `73%` of the plot radius available for rulers, whereas `inner_radius = 0.50` discards half of the ruler span immediately—so treat `0.24–0.32` as your practical upper working range unless you are drawing a sparse `8+` spoke overview specifically designed around a wide empty hub.

## How gentle curvature reshapes ribbon crossings and visual flow {#curvature-mechanics}

When all spokes are straight (`curvature = 0`), a ribbon leaving `pos = 50` on a spoke at `0°` and landing at `pos = 50` on a neighbouring spoke at `90°` turns cleanly through a symmetric quarter-circle wedge. Introducing a mild positive bend (`curvature = 0.12–0.20`) pushes the outer segment of every spoke slightly forward along the arc, giving wide flanking GC% tracks on the convex side slightly more angular room while gently cradling the concave wedge underneath. Before keeping a non-zero `curvature` in a journal figure, inspect **three concrete readability checks**: confirm that tick labels along `pos = 1..L` stay separated across the concave curve near the hub; confirm that no curved spoke tip bends close enough to its neighbour's `geom_seq_label()` to create ambiguity; and confirm that the caption notes curved spokes explicitly if your audience expects strictly straight rulers.
