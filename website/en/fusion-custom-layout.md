Equal-sized grid cells from `layout_fusion_grid()` work well for balanced comparisons, yet publication figures often pair a tall square overview on the left with a wide horizontal locus zoom on the right. **`layout_fusion()`** accepts explicit `[0, 1]` canvas rectangles (`xmin`, `xmax`, `ymin`, `ymax`) for every named panel.

## Position panels with custom rectangles {#custom-rectangles}

Define one row per panel in a small data frame, leaving a clean horizontal gutter (here `0.42` to `0.48`) for cross-panel bridges. Adding `geom_link_ribbon()` directly on the `ggchord_fusion()` root anchors automatically to the true `15–60 bp` window on sequence A in both the circular chord overview and the collinear zoom panel, while `guides = "collect"` merges shared legends neatly.

{{example:fusion-custom-panels}}

## Choosing a Fusion layout helper {#choosing-fusion-layout}

| Helper | Best for | Strength |
| --- | --- | --- |
| `layout_fusion_grid()` | Regular grids (1×2, 2×2, 1×3) | Fast proportion control via `widths` / `heights` |
| `layout_fusion(areas)` | Asymmetric journal panels, insets, L-shapes | Exact `[0, 1]` placement for every panel |
| `fusion_magnify_auto()` | Quick overview → detail zoom | Auto-derives the windowed panel and bridge ribbons |

> **Related topics in Data and operations:** [Measure and save](output.md) and [Provenance, diagnostics and performance](diagnostics.md).
