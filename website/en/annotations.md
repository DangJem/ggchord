Feature placement and label binding work the same way across Chord, Collinear, Spokes, Sankey, and Circular views. When annotations crowd one another, there are two separate decisions to make: where the feature shapes sit so you can still read their spans, and which of those shapes need labels on the figure. We demonstrate both decisions on a circular backbone below; the same `position_*()` and `label_*()` rules transfer directly to every other sequence-path coordinate system.

## Decide where feature bodies sit {#placement}

Find bases 32–40, where both gene intervals are present. A position adjustment on the gene layer separates their shapes in millimetres while leaving their source coordinates untouched. ggchord provides a family of `position_*()` helpers for different tasks:

| Position adjustment | Role |
| --- | --- |
| `position_offset()` / `position_follow()` | Fixed or data-driven signed offset in mm, or follow another named layer |
| `position_lanes()` / `position_lanes_group()` / `position_lanes_manual()` | Pack overlapping intervals into non-overlapping lanes automatically, by group, or by explicit lane index |
| `position_lanes_strand()` / `position_lanes_transcript()` / `position_lanes_frame()` | Separate features by biological strand, transcript ID, or reading frame |
| `position_spread()` / `position_offset_ends()` | Spread overlapping site/cut marks along a path, or shift start/end anchors |

{{example:first-circular}}

## Compare frame, transcript, grouped, manual and follower positions {#lane-gallery}

The four-row figure below places five specialized `position_*()` helpers side by side on identical 1,200 bp backbones:

- **`position_lanes_frame()`** separates six-frame coding intervals (`+1..+3` and `-1..-3`) onto fixed reading-frame tracks.
- **`position_lanes_transcript()`** keeps all exons sharing a `position_unit` (`transcript_id`) aligned on one horizontal isoform row.
- **`position_lanes_group()`** partitions overlapping features into ordered named lane blocks (`Core` vs. `Accessory`).
- **`position_lanes_manual()`** honours an explicit numeric `position_lane`, **`position_follow()`** locks secondary domain marks directly onto the resolved position of a named feature layer, and **`position_spread()`** separates closely spaced point sites without altering their source coordinates.

{{example:positions-lanes-gallery}}

## Bind two labels to the placed features {#anchors}

Give each interval a `feature_id` and name the feature layer. Supply rows 1 and 3 to the label layer and point its `layer` at that named layer. The middle interval participates in placement even though only the two outer intervals have labels.

Select the two intervals that need names. The two printed IDs will go to the text layer; the full three-row table still goes to the feature layer.

{{step:feature-subset-labels:names}}

Now draw both layers. Check that the middle feature still has a body even though it has no label.

{{example:feature-subset-labels}}

Read the unlabelled middle shape as a quick check. It still occupies its original interval. If you had removed its row from the feature layer as well, the figure would silently omit that observation. Keeping separate inputs for shapes and text lets you shorten the list of names without changing which features were observed.

## Choose where the text may go {#placement-policy}

Use `label_fixed()` for a known offset in mm. Here `label_repel()` puts the two names in columns outside the circle. Follow each leader to its feature. The label layer controls the `leader` setting and line style. For plasmid-scale density tuning see [dense circular maps](circular-density.md); for custom outlines see [Feature shapes](feature-shapes.md); for quantitative rings and panels see [Quantitative tracks](tracks.md).
