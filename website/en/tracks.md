A gene tells you that something occupies a region. A quantitative track tells you how much was measured there — whether along parallel rows (`coord_collinear()`), arcs (`coord_chord()`), single or concentric circles (`coord_circular()`), or above a character alignment (`coord_grid()`).

Imagine cutting a 99 bp sequence R into three equal windows and recording 2, 6 and 4 arbitrary units. Each measurement needs both an address (which 33 bases?) and a value (how high?). The same three rows will let us read a bar, overlay a line in a shared band, and wrap the identical track around a ring.

## Read the span and height of a bar {#domain}

The window midpoints are 17, 50 and 83 bp. A bar covers the width in `span`; the value at its midpoint determines its height. The middle bar spans bases 34–66 and reaches 6 on the signal scale.

{{example:gc-bars}}

To recover the middle row from the picture, read the left and right sides along the sequence and the top against the value axis. The value 6 was supplied once for that whole window. A bar gives it a visible span; it does not establish a separate measurement at every base inside.

Besides `geom_track_col()` and `geom_track_line()`, the track family includes `geom_track_point()`, `geom_track_path()`, `geom_track_step()`, `geom_track_bar()`, `geom_track_area()`, `geom_track_tile()`, and `geom_track_interval()`, all arranged inside bands configured by `layout_track()` or `add_track()`.

## Overlay the same values within one band {#shared-band}

With `add_track()`, the line connects the three bar tops at their midpoints in the same band. Read the rise from 2 to 6 and the fall to 4 on a common 0–8 scale. Follow the same change around the ring below.

{{example:gc-shared-band}}

The straight view makes the three heights easy to compare. Switch to `coord_circular()` to see where the same windows fall around a molecule. Find the tallest sector around 50 bp, opposite the origin. The line and bars still share the 0–8 value scale.

{{example:circular-gc-overlay}}

## Compare bar, step, path, tile and interval track geometries {#track-gallery}

Besides `geom_track_col()`, `geom_track_line()`, `geom_track_point()`, and `geom_track_area()`, five specialized track geometries let you stack multiple visual encodings above and below any reference backbone:

- **`geom_track_bar(stat = "identity", baseline = ...)`** — signed baseline bars highlighting positive and negative deviations (for example GC% above or below 50%).
- **`geom_track_step()`** and **`geom_track_path()`** — piecewise step curves and continuous trajectory paths.
- **`geom_track_tile()`** — compact discrete or continuous heatmap strips mapped to `fill`.
- **`geom_track_interval()`** — annotated span bands along a quantitative track lane.

Each track declares its own `side`, `order`, `thickness` (in mm), and `gap`, and scopes its Y axis or fill scale independently via `scale_for(..., tracks = ...)` or `scale_for(..., layers = ...)`.

{{example:tracks-all-geoms}}

## Separate thickness from the data value {#units}

The circular example reserves 12 mm for the track. A thicker band gives each signal unit more room on the page, while the y-axis limits remain governed by your `scale_y_continuous()` or `scale_for()` rules (see [Track and visual scale scope](scale-scope.md)). For a recorded signal, see how to [read a bedGraph or BigWig file](import-signals.md); for tracks on multi-ring circles or grids, see [Multi-ring circular maps](circular-rings.md) and [Tracks, cuts and arcs on a grid](grid-annotations.md).
