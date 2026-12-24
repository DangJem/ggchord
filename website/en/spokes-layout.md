In the introductory lesson you saw how `coord_spokes()` projects every reference as a straight ruler radiating from a central hub. To turn a spokes diagram into a publication-ready multi-genome figure, you need control over hub clearance, spoke curvature, clade grouping, and quantitative tracks running along each spoke.

## Hub clearance, spoke curvature and grouped sectors {#geometry}

Four parameters in `coord_spokes()` govern the global star geometry:

- **`inner_radius`** opens a clean central hub (for example `0.25`–`0.35`) so the start of every sequence never crowds into one point.
- **`start_angle`** rotates the entire star to align your focal sequence with a natural compass direction.
- **`curvature`** gently bends each straight spoke into a sweeping arc when you want softer visual flow between neighboring arms.
- **`group_gap`** works with `layout_sequences(group_by = seq_groups(...))` to separate sequence clades into distinct angular sectors.

When homologous ribbons connect non-adjacent spokes across the hub, combine `curvature` with `avoid = "smooth"` on `geom_link_ribbon()` so ribbons route smoothly around intervening axes rather than collapsing into a dark central knot.

## Attach quantitative tracks to radiating spokes {#tracks}

Because `coord_spokes()` projects the exact same local `(along, across)` coordinate grammar as `coord_collinear()`, any quantitative track defined with `layout_track(..., side = "positive")` or `side = "negative"` attaches seamlessly alongside every spoke. In the example below, four bacteriophage genomes are grouped into two clades with `group_gap = 26`, each spoke carries a 1,500 bp sliding-window GC% area track (`geom_track_area()`), and sequence labels anchor cleanly beyond each spoke tip.

{{example:spokes-geometry-tracks}}

> **Data and operations deep dive:** Learn all ten quantitative track geometries in [Quantitative tracks](tracks.md), sequence grouping rules in [Sequence layout, windows and groups](multi-sequence-layout.md), and independent track Y-axis scoping in [Scale scope](scale-scope.md).
