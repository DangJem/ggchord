Show every feature you need, then choose which names to print. This pUC19 example labels two CDS while retaining all nine placed features.

## Decide where feature bodies sit {#placement}

Inspect the cluster near the origin before adding text. A position on the feature layer separates overlapping shapes in millimetres. The reference and base coordinates still determine where each shape belongs along the ring.

{{example:first-circular}}

## Bind two labels to the placed features {#anchors}

Keep the bundled `feature_id` column and give the feature layer a name. Each label uses that identifier to find its feature. The label data select the two CDS and specify that layer in `anchor_layer`. The label reads the placed arrow's identity and anchor, even though the other seven feature rows were omitted from the label data.

{{example:feature-subset-labels}}

## Choose where the text may go {#placement-policy}

A fixed `layout_label_fixed()` is useful for a few short labels when you know their offset. For longer labels, `layout_label_repel()` searches for room. Here outside columns keep the lacZα and AmpR names away from the short features. Set `leader` and its line style on the label layer so the line leads back to the same feature. Try [the dense map](circular-density.md) to compare available space at export size.

Next, [add a quantitative ring](tracks.md) to the same reference.
