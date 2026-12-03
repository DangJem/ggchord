Start with two overlapping genes, then try three feature intervals on the same 100 bp teaching ring. You can place all three shapes and label just the two you want to name.

## Decide where feature bodies sit {#placement}

Find bases 32–40, where both gene intervals are present. A position adjustment on the gene layer separates their shapes in millimetres. Their endpoints still refer to the same bases.

{{example:first-circular}}

## Bind two labels to the placed features {#anchors}

Give each interval a `feature_id` and name the feature layer. Supply rows 1 and 3 to the label layer and point its `anchor_layer` at that named layer. The middle interval participates in placement even though only the two outer intervals have labels.

{{example:feature-subset-labels}}

## Choose where the text may go {#placement-policy}

Use `layout_label_fixed()` for a known offset. Here `layout_label_repel()` puts the two names in columns outside the circle. Follow each leader to its feature. The label layer controls the `leader` setting and line style. Compare the same choices at publication size on the [dense map](circular-density.md).

Next, [add a quantitative ring](tracks.md) to the same reference.
