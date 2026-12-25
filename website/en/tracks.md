Feature layers mark *where* biological elements sit; quantitative tracks show *how much* was measured along each sequence — whether on parallel rows (`coord_collinear()`), circular arcs (`coord_chord()`), single or concentric rings (`coord_circular()`), radiating axes (`coord_spokes()`), or residue alignments (`coord_grid()`).

We start with a minimal 99 bp sequence R split into three equal 33 bp windows carrying values `2`, `6`, and `4`, showing how one table drives bars, overlaid lines, and circular bands before introducing the full set of track geometries.

## Read the span and height of a bar {#domain}

Window midpoints sit at 17, 50, and 83 bp, with `span` setting each bar's exact window width along the ruler. The middle bar covers bases 34–66 and reaches `6` on the track's Y scale.

{{example:gc-bars}}

Each bar represents one window summary rather than 33 independent base-level measurements. Alongside `geom_track_col()` and `geom_track_line()`, `ggchord` provides `geom_track_point()`, `geom_track_path()`, `geom_track_step()`, `geom_track_bar()`, `geom_track_area()`, `geom_track_tile()`, and `geom_track_interval()`, all hosted inside bands created by `layout_track()` or `add_track()`.

## Overlay multiple geometries in one shared band {#shared-band}

Calling `add_track()` lets `geom_track_col()` and `geom_track_line()` share one band and a common `0–8` Y scale.

{{example:gc-shared-band}}

Switching only the coordinate line to `coord_circular()` wraps the exact same bars, line, and `0–8` scale around a circular molecule.

{{example:circular-gc-overlay}}

## Compare bar, step, path, tile and interval track geometries {#track-gallery}

Five additional geometries cover signed deviations, piecewise steps, trajectories, heat strips, and span bands on any reference sequence:

- **`geom_track_bar(stat = "identity", baseline = ...)`** — bars extending above or below a baseline (such as 50% GC).
- **`geom_track_step()`** and **`geom_track_path()`** — piecewise step profiles and continuous trajectories.
- **`geom_track_tile()`** — compact discrete or continuous heat strips.
- **`geom_track_interval()`** — annotated interval bands aligned within a quantitative track lane.

Each track controls its own `side`, `order`, `thickness` (mm), and `gap`, and scopes axes or fills independently via `scale_for()`.

{{example:tracks-all-geoms}}

## Separate physical thickness from data values {#units}

Setting `thickness = 12` reserves 12 mm of perpendicular space on the page; data magnitude remains governed purely by the track's Y scale (`scale_y_continuous()` or `scale_for(..., tracks = ...)` — see [Track and visual scale scope](scale-scope.md)). To compute binned coverage proportions or `after_stat(mean_depth)` directly from feature intervals, pair a bar or area layer with `stat_coverage(binwidth = ...)`.

Area and bar tracks anchor to `baseline = 0` by default. If your explicit Y `limits` exclude the baseline (for example `limits = c(30, 70)` while `baseline = 0`), `ggchord` raises an error so you either include `0` in `limits` or set `baseline = 50` explicitly rather than silently truncating bars. To load external signal tracks, see [Read signals and window statistics](import-signals.md); for tracks on concentric circles or grids, see [Multi-ring circular maps](circular-rings.md) and [Grid tracks, cuts and arcs](grid-annotations.md).
