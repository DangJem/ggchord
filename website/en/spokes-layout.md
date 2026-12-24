Beyond the basic star layout, `coord_spokes()` provides fine control over hub size, gentle spoke bending, clade sector spacing, external tip labels, and quantitative tracks running directly along each radiating axis.

## Hub clearance, spoke curvature and grouped sectors {#geometry}

Four parameters shape the spoke frame:

- **`inner_radius`** opens central space (typically `0.20`–`0.35`) so sequence origins stay separated.
- **`start_angle`** rotates the star to place a focal sequence at a chosen compass bearing.
- **`curvature`** bends straight spokes gently along an arc.
- **`group_gap`** pairs with `layout_sequences(group_by = seq_groups(...))` to separate sequence clades into distinct angular wedges.

Pair `geom_link_ribbon(avoid = "smooth")` whenever ribbons need to clear intervening spokes cleanly. For external spoke names, anchor `geom_seq_label(anchor = "end", label_layout = label_fixed(offset_along = 6))` just beyond each spoke tip and pass `coord_spokes(fit = "labels")` so labels stay inside the canvas.

## Attach quantitative tracks to radiating spokes {#tracks}

Because `coord_spokes()` uses the same `(along, across)` track frame as `coord_collinear()`, any track declared with `layout_track()` attaches directly alongside each spoke. Below, four grouped sequences carry an outer GC% area track (`geom_track_area()`) with its own scoped Y axis (`scale_for(..., tracks = "gc")`).

{{example:spokes-geometry-tracks}}

> **Related topics in Data and operations:** [Quantitative tracks](tracks.md), [Sequence layout, windows and groups](multi-sequence-layout.md), and [Scale scope](scale-scope.md).

Continue to the complete four-genome worked study in the [four-genome spokes flagship](case-radial.md).
