A dense plasmid map can have plenty of room for feature arrows yet too little room to spell out every label at once. Before enlarging the canvas, decide which annotations readers must identify by name, keep all physical feature shapes in the plot, and use `ggchord`'s circular label controls to eliminate collisions systematically.

## Label a curated subset without dropping features {#geometry}

Below, three overlapping intervals sit near bases 24–32. We draw **all three** feature bodies in `geom_feature(id = "features")` so lane geometry stays complete, then pass only the first and third rows (matched by `feature_id`) into `geom_feature_label(layer = "features")`.

{{step:feature-subset-labels:names}}

Draw all three bodies and attach only those two names; follow each leader line back to its own feature lane:

{{example:feature-subset-labels}}

## Three controls for crowded plasmid maps {#full}

When scaling up to real vectors such as [pUC19](case-circular.md) or [pETDuet-1](plasmid-duet.md), three parameters carry most of the weight:

1. **`layout_annotations(preset = "circular_inside")`**: activates circular interior-plus-exterior label presets tuned for plasmid diagrams.
2. **`geom_feature_label(..., repeats = "collect")`**: gathers nearby features that share the same label under one shared bracket and count instead of printing duplicate callouts.
3. **`label_repel(region = "on_feature", fallback = c("inside", "outside"))`**: tries placing each name directly on its arrow first, then falls back cleanly to an interior callout or an exterior leader line only when space runs short.

## Inspect difficult regions at the intended physical dimensions {#size}

Always audit crowded callouts at your real export dimensions with **`diagnose_ggchord(p, width = 10, height = 8, units = "in")`**: it lists any unplaced or overflowing annotations so you can adjust `offset`, `fallback`, `fit`, or canvas size intentionally. Rescaling an RStudio preview screenshot reuses the old placement — re-measure whenever device, font, or size changes.

Next: compare multiple plasmids or organelle genomes simultaneously on concentric circles in [Multi-ring circular maps](circular-rings.md), or browse all thirteen real vectors in the [plasmid catalogue](plasmid-catalog.md).
