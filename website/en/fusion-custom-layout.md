`layout_fusion_grid()` handles uniform rows and columns, but real publication figures rarely consist of equal-sized squares. A circular or chord overview often looks best in a tall square panel on the left while a focused collinear locus stretches across a wide landscape rectangle on the right. **`layout_fusion()`** gives you direct normalized canvas coordinates (`xmin`, `xmax`, `ymin`, `ymax`) for every panel.

## Position panels with asymmetric `layout_fusion()` rectangles {#custom-rectangles}

Build a small data frame with one row per named panel specifying `panel`, `xmin`, `xmax`, `ymin`, and `ymax` in `[0, 1]` canvas units, and pass it to `layout_fusion()`. Leave explicit gutters between rectangles (such as `0.43` to `0.47` horizontally) so cross-panel ribbons have clean breathing room to bridge the two views.

Then add **`geom_link_ribbon()`** directly onto the `ggchord_fusion()` object using `panel_path` and `panel_path2` alongside standard `seq_id/start/end` coordinates. Because `ggchord` retains true biological coordinates inside both the full-genome chord overview and the 11–21 kb windowed collinear view (`layout_sequences(windows = ...)`), the connecting ribbon attaches to the exact homologous interval on both sides automatically — and `guides = "collect"` consolidates legends cleanly below the combined figure.

{{example:fusion-custom-panels}}

## Choosing between `layout_fusion_grid()`, `layout_fusion()` and `fusion_magnify_auto()` {#choosing-fusion-layout}

| Layout helper | Best suited for | Key advantage |
| --- | --- | --- |
| `layout_fusion_grid(ncol, nrow, widths, heights)` | Balanced multi-panel comparisons (2×2, 1×3) | Zero coordinate arithmetic; quick proportion tuning |
| `layout_fusion(areas)` | Asymmetric journal layouts, inset overlays, L-shaped panels | Exact `[0, 1]` placement for every panel rectangle |
| `fusion_magnify_auto()` | Rapid overview → zoomed detail drill-downs | Automatically derives the cropped detail panel and bridge ribbons from one source interval |

> **Data and operations deep dive:** Review exact physical export sizing in [Output size and file export](output.md), and layout diagnostics in [Inspecting plots and diagnostics](diagnostics.md).
