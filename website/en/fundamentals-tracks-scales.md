Once you combine genes, homology ribbons, and quantitative signals (GC%, read depth, conservation) in one figure, two practical questions arise immediately: how to attach a quantitative strip onto a sequence backbone, and how to give two layers **different fill scales** without colliding in ggplot2. This lesson solves both and introduces the physical-size export workflow you should use for every publication figure.

## Attach quantitative tracks with `layout_track()` {#tracks}

A track is a dedicated physical band (in millimetres) running parallel to every sequence (or selected `rings` / `rows`). Declare its slot with **`layout_track("gc", side = "positive", thickness = 10, gap = 2)`**, then populate it with any `geom_track_*()` geometry referencing `track = "gc"`:

- `geom_track_area()` / `geom_track_line()` / `geom_track_point()` / `geom_track_step()` for continuous signals along `pos`
- `geom_track_col()` / `geom_track_bar()` for binned counts or coverage
- `geom_track_tile()` / `geom_track_interval()` for segmented windows or heat strips
- `stat_coverage(binwidth = ...)` to compute interval coverage or `after_stat(mean_depth)` directly from a feature table

Note a helpful scientific guardrail: area and bar tracks draw from a baseline (`baseline = 0` by default). If you set Y limits that exclude the baseline (such as `limits = c(30, 70)` with default `baseline = 0`), `ggchord` stops and asks you to either include `0` in `limits` or set `baseline = 50` explicitly so bar/area heights are never visually truncated by accident.

## Resolve shared aesthetic conflicts with `scale_for()` {#scale-for}

In standard ggplot2, every layer shares a single `fill` scale. In genomics, however, you routinely map `geom_gene(aes(fill = strand))` (discrete) AND `geom_link_ribbon(aes(fill = identity_pct))` (continuous) in the exact same plot — which would fail with *"Incompatible mappings for shared fill"* if left unscoped.

**`scale_for()`** solves this cleanly by scoping any scale to specific named layers (`layers = "genes"`) or named tracks (`tracks = "gc"`):

{{example:fundamentals-tracks-scales}}

Notice all three scoped scales working in harmony in the figure above: `scale_fill_strand()` colours only the `"genes"` layer, `scale_fill_identity_pct()` colours only the `"hits"` ribbons, and `scale_y_continuous("GC (%)", limits = c(0, 75))` sets the Y axis solely for the `"gc"` track.

## Preview, diagnose and save at exact physical dimensions {#export}

Because lane widths (`thickness`), gaps (`row_gap`, `offset`), and label collision boxes (`label_repel()`) are computed in **real millimetres**, resizing an interactive RStudio plot pane does *not* re-run label packing cleanly for final publication dimensions. Always adopt this three-step finish for real figures:

1. **Preview at target print size:** `preview <- view_ggchord(p, width = 180, height = 110, units = "mm")` renders the exact target canvas and returns measured overflow metrics in `preview$measurement`.
2. **Audit placement issues:** `diagnose_ggchord(p, width = 180, height = 110, units = "mm")` reports any dropped, overlapping, or clipped labels before you export.
3. **Save with matching dimensions:** `ggsave("figure.pdf", plot = p, width = 180, height = 110, units = "mm")` (or PNG/SVG using the exact same `width`, `height`, and `units`).

> **Further reading in Data and operations:** See [Quantitative tracks](tracks.md), [Scale scope](scale-scope.md), [Output and physical sizing](output.md), and [Diagnostics](diagnostics.md).

Next: distinguish interval ribbons from point links in [Connect positions and intervals](multi-sequence-links.md), then compare the four multi-sequence projections in [Compare four coordinate systems](multi-sequence-views.md).
