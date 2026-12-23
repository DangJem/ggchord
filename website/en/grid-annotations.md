A `coord_grid()` panel is not limited to coloured letters. Because every cell carries both its alignment `column` and its source `pos`, you can overlay column-level quantitative tracks, interval features, interbase cleavage cuts, intramolecular pairing arcs, and cross-row ribbons in the exact same coordinate frame.

## Column tracks, boundary cuts and pairing arcs {#overlays}

The example below computes per-column non-gap occupancy directly with `alignment_statistics()` and plots it in a top bar track (`geom_track_col()`). On the reference row, `geom_cuts(..., coord_space = "column")` marks true interbase boundaries, while `geom_link_line(..., route = "arc", coord_space = "column")` links a base pair within the same row.

{{example:grid-cuts-arcs}}

## Column space vs. source space {#spaces}

When adding `geom_feature()`, `geom_site()`, `geom_cuts()`, `geom_link_line()`, or `geom_link_ribbon()` onto a Grid panel, set `coord_space = "column"` to address alignment columns directly, or `coord_space = "source"` to project source sequence positions across any internal gaps automatically.

- `geom_link_line(route = "arc")` connects two positions on the **same row** within a single wrap block (ideal for RNA stems or palindromes).
- `geom_link_line(route = "straight" / "curve")` and `geom_link_ribbon()` connect **different rows** within the same wrap block, preserving full outer cell edges across internal gaps.
- Connections that span across separate wrap blocks raise an explicit error rather than drawing misleading cross-block lines.

> **Further reading in Data and operations:** See [Quantitative tracks](tracks.md) for all track geoms and four-side Grid tracks, and [Scale scope](scale-scope.md) for binding Y scales to tracks.

Continue to the [Opuntia DNA alignment flagship case](case-grid.md).
