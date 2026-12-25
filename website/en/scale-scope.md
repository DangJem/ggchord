A peak of 6 reads looks twice as high on a 0–8 axis as it does on a 0–16 axis of the same physical height. Before comparing two peaks, check which track owns each axis. A colour scale answers a different question: which observations should the same colour represent?

## Give one track an axis {#one}

Run the examples in order. The reference has a source ID and a length in bases. The three teaching observations have the same source ID, a one-based position and a read count. The reference does not contain the signal, and the signal does not need a track ID.

```{.r}
library(ggplot2)
library(ggchord)

ref <- data.frame(seq_id = "A", length = 100)
signal <- data.frame(
  seq_id = "A", pos = c(20, 50, 80), value = c(2, 6, 4), value_unit = "reads"
)
head(signal)

base <- ggchord(ref) +
  geom_seq(aes(seq_id = seq_id, length = length)) +
  coord_collinear()
one <- base + add_track(
  geom_track_line(
    aes(seq_id = seq_id, pos = pos, y = value),
    data = signal, measure = "depth", id = "line"
  ),
  id = "sample", thickness = 12
)
axis8 <- scale_y_continuous(name = "Depth (reads)", limits = c(0, 8))
implicit <- one + axis8
explicit <- one + scale_for(axis8, tracks = "sample")
track_limits(implicit)$limits[[1]]
track_limits(explicit)$limits[[1]]
implicit
```

Both queries should return `c(0, 8)`. At position 50 the reading is 6 in either plot. The shorthand works because adding the line selected its track. The explicit form names that same track. Neither changes `one`. The 12 mm thickness controls the space on the page, not the number of reads.

## Predict the next target {#order}

A target is chosen when you add the scale. Later layers do not move a scale already assigned to a track. A new numerical layer in that same track shares its axis, even if you add it later.

| Component just added | Effect on the next scale |
| --- | --- |
| A track layer or `add_track()` | Selects the whole track. A bare `scale_y_continuous()` needs a track with a numerical height. |
| A feature, backbone or ordinary ggplot2 layer | Selects that layer for `scale_for()` without a selector. A bare track Y scale no longer has a target. |
| A theme, coordinate, scale or layout patch | Keeps the selection. Naming a different track in a patch does not select it. |
| A list of components | Applies the same rules from left to right. |

```{.r}
features <- data.frame(seq_id = "A", start = 35, end = 60, type = "CDS")
annotated <- one + geom_feature(
  aes(seq_id = seq_id, start = start, end = end, fill = type),
  data = features, id = "genes"
)
with_axis <- annotated + scale_for(axis8, tracks = "sample")
track_limits(with_axis)$limits[[1]]
```

Here the explicit selector restores the 0–8 axis. Adding `axis8` directly to `annotated` instead would fail at build time: ggchord does not search backwards past the feature. A theme inserted between the track and its axis would have been harmless. In a reusable plotting function, prefer named targets.

## Compare two tracks without confusing two layers {#many}

Here points and a line show the same observations in a single band. A second sample has twice the depth. Both tables carry the same unit and both layers in the first band declare the same measure.

```{.r}
second <- signal
second$value <- 2 * signal$value
pair <- base +
  add_track(
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = value), data = signal, measure = "depth", id = "trace"),
    geom_track_point(aes(seq_id = seq_id, pos = pos, y = value), data = signal, measure = "depth", id = "dots"),
    id = "first", thickness = 12
  ) +
  add_track(
    geom_track_line(aes(seq_id = seq_id, pos = pos, y = value), data = second, measure = "depth", id = "other"),
    id = "second", thickness = 12
  )
axis16 <- scale_y_continuous(name = "Depth (reads)", limits = c(0, 16))
separate <- pair + axis16 + scale_for(axis8, tracks = "first")
together <- pair + scale_for(axis16, tracks = c("first", "second"))
ids <- c("first", "second")
track_limits(separate, tracks = ids)[c("track", "limits")]
track_limits(together, tracks = ids)[c("track", "limits")]
together
```

In `separate`, the bare scale targets the second track: the limits are 0–8 and 0–16. Both peaks occupy the same fraction of their axes. In `together`, both limits are 0–16. Now the peak at 12 is twice the height above zero of the peak at 6. Joint training does not combine the observations or move them into a single band.

Do not jointly train reads and percentages. Changing an axis title does not convert units. For comparable quantities, use the same measurement definition, units and transformation. Track Y accepts continuous scales without secondary axes. In a faceted view, `by = "panel"` trains the selected tracks separately in each facet; the default is `by = "shared"`.

## Separate visual scales from numerical axes {#visual}

Ordinary mappings train together by aesthetic unless given their own scope. A fixed fill outside `aes()` does not train a scale. A discrete feature type and a continuous score cannot use one fill scale. Give each its own key, even when they come from the same table.

```{.r}
scores <- data.frame(seq_id = "A", start = 68, end = 90, score = 0.7)
coloured <- annotated +
  scale_for(scale_fill_manual(values = c(CDS = "#187B77")), layers = "genes") +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, fill = score),
    data = scores, id = "confidence"
  ) +
  scale_for(scale_fill_gradient(name = "Score", limits = c(0, 1)))
coloured
```

The last call targets `confidence`. An ordinary `scale_fill_gradient()` is not shorthand for “the preceding layer only”; it governs unscoped fill mappings. A scoped visual scale needs a matching mapping on each selected layer. Use `layers` to isolate just one member of a track. Use `tracks` for all its members. In a multi-genome plot combining genes, homology ribbons, and a GC% track, the same pattern keeps `scale_for(scale_fill_strand(), layers = "genes")`, `scale_for(scale_fill_identity_pct(), layers = "hits")`, and `scale_for(scale_y_continuous("GC (%)"), tracks = "gc")` completely independent.

## Diagnose conflicts {#diagnose}

For sequence paths, use `scale_seq_continuous()` for position; for Grid use `scale_seq_discrete()` for columns. In a dot plot the native X and Y scales belong to the two source axes, not to a track.

A second bare Y scale for the same track replaces the first with a message. A Y declaration wrapped in `scale_for()` wins over a bare declaration regardless of order. Two overlapping scoped Y declarations are an error, as are two scoped visual declarations for the same layer and aesthetic. If selecting track Y by layer IDs, include every numerical member of each track. Do not select only the points of a line-and-point track.

Use `track_limits()` on a sequence-path plot to check the fitted limits. With several tracks, supply their IDs; `status = "unknown"` means the measurement evidence is incomplete. To locate a problem, try `diagnose_ggchord(with_axis)` and inspect the message from `ggplot_build(with_axis)`. A source check alone cannot establish that a legend fits.

## Compose views without rebinding their axes {#fusion}

Set track Y on each child before composing it. A Fusion root does not inherit the last track of a child. The selector below pairs a panel path with a layer ID, so both views can use the same layer name. Each view retains its own track limits.

```{.r}
targets <- data.frame(layer_id = c("genes", "genes"))
targets$panel_path <- I(list("left", "right"))
views <- ggchord_fusion(list(left = with_axis, right = annotated)) +
  scale_for(scale_fill_manual(values = c(CDS = "#187B77")), layers = targets)
```

This shares a visual scale, not an axis. An empty path selects a root link. Without a selector, a root scope can target the active root link, never a child track. Collecting guides changes where keys appear; it is not evidence of compatible units. See [track geometry](tracks.md) and [two fill legends](styling.md#styles).
