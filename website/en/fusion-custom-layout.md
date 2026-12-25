Grids from `layout_fusion_grid()` work well for balanced rows and columns, yet publication figures frequently break out of rigid grid tracks: a tall square chord overview sitting next to a short horizontal zoom strip, six asymmetric panels filling every square centimetre of a journal double column, or a magnifying-glass inset tucked neatly into the empty corner of a circular plasmid map. **`layout_fusion()`** accepts explicit rectangular bounding boxes (`xmin`, `xmax`, `ymin`, `ymax`) for every named panel in relative canvas fractions, millimetres, or inches.

## Position asymmetric panels with `[0, 1]` rectangles {#custom-rectangles}

Build a small data frame containing one row per registered panel with required columns `panel`, `xmin`, `xmax`, `ymin`, and `ymax`. Bounds use standard Cartesian origin at the **lower-left corner** of the composition canvas (`xmin = 0, ymin = 0` bottom-left; `xmax = 1, ymax = 1` top-right). Here `"overview"` occupies `x = [0.00, 0.42]`, `y = [0.05, 0.95]` while `"zoom"` occupies a shorter horizontal strip `x = [0.48, 1.00]`, `y = [0.18, 0.82]`, leaving an intentional `0.06` horizontal gutter so the red `geom_link_ribbon()` bridge curves smoothly between the two panels without touching adjacent tick labels.

{{example:fusion-custom-panels}}

Because `layout_fusion()` enforces `allow_overlap = FALSE` by default, accidentally colliding two panel rectangles triggers an immediate validation error (`overlapping areas require allow_overlap = TRUE`) instead of silently painting one panel over another.

## Build an overlapping magnifying-glass inset {#inset}

When you deliberately want a detail view to float over unused corner space inside an overview panel, pass `allow_overlap = TRUE` and include an optional numeric `z` column to declare explicit stacking order (smaller `z` draws first at the back; larger `z` draws on top in front). Setting an opaque white `plot.background` and `panel.background` with a crisp border colour on the inset panel visually separates it cleanly from the ivory canvas behind it.

{{example:fusion-inset-overlay}}

Notice how `fusion_magnify_manual()` works seamlessly alongside `allow_overlap = TRUE`: the dotted leader connects the exact `260–620 bp` arc on the circular overview straight to the facing border of the floating inset box (`z = 2`). Always remember to check that the inset rectangle covers only whitespace or non-critical arcs of the background panel (`z = 1`), and verify the overlap at your final print dimensions because relative fractions stretch differently between square and widescreen canvases.

## Choose between `relative`, `mm`, and `in` units {#units}

`layout_fusion()` supports three explicit coordinate units via `units`:

| `units` value | Coordinate meaning | Best suited for |
| --- | --- | --- |
| `"relative"` (default) | Canvas fractions strictly inside `[0, 1]` | Responsive figures resized freely across slides or web previews |
| `"mm"` | Exact millimetres from lower-left corner | Journal figures requiring fixed column widths (e.g., `85 mm` / `180 mm`) |
| `"in"` | Exact inches from lower-left corner | Direct alignment with `ggsave(width = ..., height = ..., units = "in")` |

For `"mm"` and `"in"`, any rectangle extending past the target device canvas (`bounds > 1 + 1e-10` after dividing by canvas size) fails immediately with `panel allocation lies outside the canvas`. When using `"mm"` or `"in"` inside a figure that also adds root `labs(title = ...)` or collected outside legends, remember that native plot decorations and outside guide boxes subtract their physical width and height **first** before child rectangles are placed inside the remaining content canvas.

## Gutter sizing and layout helper selection {#choosing-fusion-layout}

Use this quick decision table when picking a composition layout:

| Helper | Best for | Key advantage |
| --- | --- | --- |
| `layout_fusion_grid()` | Regular rows, columns, and spanned cells | Automatic gap subtraction and weight normalization |
| `layout_fusion(areas)` | Asymmetric journal panels, L-shaped clusters, insets | Exact `[0, 1]`, `mm`, or `in` bounds plus optional `z` order |
| `fusion_magnify_auto()` | Fast overview-to-detail zooms | Derives the zoomed panel, bridge, and provenance automatically |

Whenever drawing cross-panel ribbons with `layout_fusion()`, leave at least **`0.05`–`0.08`** of relative canvas gutter (roughly `8–15 mm` on a `180 mm` wide figure) between connected panels so curved Bezier handles breathe cleanly without slicing across axis numbers or panel titles.

## Validation rules to remember {#validation}

Every call to `layout_fusion()` checks five strict invariants:
1. All required columns (`panel`, `xmin`, `xmax`, `ymin`, `ymax`) are present, with `panel` holding unique nonempty character strings.
2. Every bound is finite, non-negative, ordered (`xmin < xmax`, `ymin < ymax`), and `<= 1` when `units = "relative"`.
3. Every registered view receives exactly one row in `areas`; missing or extra panel IDs fail at render time listing exact mismatches.
4. `z`, if supplied, must contain finite numbers.
5. Intersecting rectangles are rejected unless `allow_overlap = TRUE` is explicitly declared.


## Designing publication double-column figures in millimetres {#journal-mm}

Scientific journals publish exact figure widths — typically `85–90 mm` for a single column and `170–180 mm` for a double column. Instead of guessing relative decimals on a laptop monitor and rescaling later (which alters font sizes and gap thicknesses unpredictably), build `areas` straight in `units = "mm"` matched to your `ggsave()` call:

```r
# Exact 180 × 110 mm double-column figure with a 10 mm horizontal gutter
areas_mm <- data.frame(
  panel = c("overview", "detail"),
  xmin = c(0, 90),
  xmax = c(80, 180),
  ymin = c(5, 18),
  ymax = c(105, 92)
)
layout_fusion(areas_mm, units = "mm")
```

Notice that `overview` is `80 × 100 mm`, leaving clean vertical margins above and below the circular arc, while `detail` spans `90 × 74 mm` across a crisp `10 mm` gutter (`x = 80..90`). Remember that if you also add a root `labs(title = ...)` or collected `legend.position = "bottom"`, those decorations shrink the inner content canvas before `areas_mm` is evaluated — so either leave headroom in `ggsave(height = ...)` or verify exact remaining dimensions with `export_ggchord_layout(..., stages = "geometry")$metadata$content_canvas_mm`.

## Z-order layering and translucent inset caveats {#z-order}

When `allow_overlap = TRUE`, `ggchord_fusion_rectangles()` sorts panels in ascending `z` order (`rects[order(z)]`). Ties follow row order inside `areas`. Remember how Fusion layers foregrounds and bridges:
- Each child panel renders inside its own viewport at its assigned `z` position. An opaque `plot.background` on a higher-`z` inset (`z = 2`) cleanly covers everything directly underneath it inside `z = 1`.
- Cross-panel `geom_link_ribbon()` and `fusion_magnify_manual()` leaders render in the **overlay stratum above child backgrounds**, so dotted leaders stay visible between `z = 1` and `z = 2`.
- Keep inset `plot.margin` modest (`margin(4, 6, 4, 6)`) and avoid heavy drop-shadow effects or thick outer strokes that steal space from the inset sequence ruler.

When combining three or more overlapping rectangles — such as a main chromosome map with two zoomed callout boxes at different corners — assign distinct integers (`z = c(1, 2, 3)`) and run `diagnose_ggchord()` at final export dimensions to confirm that neither inset obscures critical axis labels or feature arrows on the main panel.

## Replacing a custom layout dynamically {#replace-custom}

Because `layout_fusion()` returns a declarative specification object rather than mutating child plots, adding `+ layout_fusion(areas_v2)` onto an existing `ggchord_fusion()` replaces the earlier layout (and updates `allow_overlap` to match the new specification) without rebuilding any child panel data or rerunning source callbacks. That makes A/B testing two journal layouts — say, a wide landscape strip vs. a compact square poster — fast and completely lossless.


## Common layout pitfalls and quick repairs {#pitfalls-custom}

Custom rectangle placement grants complete creative control, yet four avoidable slips show up repeatedly in user scripts:

| Slip | Observed error or visual defect | Quick repair |
| --- | --- | --- |
| Origin confusion (`y = 0` assumed at top) | Upper and lower rows appear inverted vertically | Remember Cartesian origin: `ymin = 0` is the **bottom** edge and `ymax = 1` is the **top** edge |
| Zero gutter between linked panels | Cross-panel ribbons clip tightly against axis ticks or titles | Reserve at least `0.05–0.08` relative gap (`8–15 mm` in physical units) between bridged edges |
| Mixing `units = "mm"` with relative `[0, 1]` values | Every panel shrinks into a microscopic 1 mm corner speck | Match numeric bounds strictly to declared `units` (`"relative"`, `"mm"`, or `"in"`) |
| Transparent inset background (`fill = NA`) | Background arc and labels bleed straight through the inset ruler | Give higher-`z` insets an opaque white `plot.background` and `panel.background` |

Taking sixty seconds to sketch a quick paper grid with lower-left `(xmin, ymin)` and upper-right `(xmax, ymax)` coordinates — or testing a translucent panel border temporarily while tuning bounds — saves far more time than nudging decimals blindly through trial renders. Once every panel clears its neighbours cleanly and cross-panel ribbons curve smoothly across their gutters, strip away any temporary guide borders and re-export your final PDF and high-resolution PNG at the exact journal column width.


When sharing a custom layout script with teammates or depositing it as supplementary code, include a short comment directly above `areas` recording the target `width`, `height`, and `units` passed to `ggsave()`. Because `layout_fusion()` couples physical gutters and inset proportions tightly to that aspect ratio, capturing the intended canvas dimensions right beside the rectangle coordinates ensures anyone rerunning the script reproduces the exact journal framing on the very first attempt.
