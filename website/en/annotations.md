When two names collide, there are two separate decisions to make. Where can the feature shapes sit so you can still read their spans? Which of those shapes actually needs a name on the figure? We will solve the first problem with two overlapping genes, then use a three-feature ring to label just the first and last features.

## Decide where feature bodies sit {#placement}

Find bases 32–40, where both gene intervals are present. A position adjustment on the gene layer separates their shapes in millimetres. Their endpoints still refer to the same bases.

{{example:first-circular}}

## Bind two labels to the placed features {#anchors}

Give each interval a `feature_id` and name the feature layer. Supply rows 1 and 3 to the label layer and point its `anchor_layer` at that named layer. The middle interval participates in placement even though only the two outer intervals have labels.

Select the two intervals that need names. The two printed IDs will go to the text layer; the full three-row table still goes to the feature layer.

{{step:feature-subset-labels:names}}

Now draw both layers. Check that the middle feature still has a body even though it has no label.

{{example:feature-subset-labels}}

Read the unlabelled middle shape as a quick check. It still occupies its original interval. If you had removed its row from the feature layer as well, the figure would silently omit that observation. Keeping separate inputs for shapes and text lets you shorten the list of names without changing which features were observed.

## Choose where the text may go {#placement-policy}

Use `layout_label_fixed()` for a known offset. Here `layout_label_repel()` puts the two names in columns outside the circle. Follow each leader to its feature. The label layer controls the `leader` setting and line style. Compare the same choices at publication size on the [dense map](circular-density.md).

Next, [add a quantitative ring](tracks.md) to the same reference.

To choose or customize the outline, see [Feature Shapes](feature-shapes.md).
