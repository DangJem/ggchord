Feature placement and label binding follow one shared mechanism across Chord, Collinear, Spokes, Sankey, and Circular coordinates. Crowded regions raise two separate questions: where feature *shapes* sit in millimetres so intervals remain readable, and which of those shapes receive *text labels*.

## Separate overlapping feature bodies {#placement}

Where two genes overlap (bases 32–40 below), a `position_*()` helper separates their shapes radially or vertically in millimetres without touching source coordinates:

| Position helper | Behaviour |
| --- | --- |
| `position_offset()` / `position_follow()` | Signed fixed offset in mm, or track the resolved position of another named layer |
| `position_lanes()` / `position_lanes_group()` / `position_lanes_manual()` | Auto-pack overlapping spans, partition by group, or obey explicit numeric lanes |
| `position_lanes_strand()` / `position_lanes_transcript()` / `position_lanes_frame()` | Separate features by biological strand, transcript ID, or six reading frames |
| `position_spread()` / `position_offset_ends()` | Spread crowded point sites along the backbone, or offset ribbon endpoints |

{{example:first-circular}}

## Compare frame, transcript, grouped, manual and follower lanes {#lane-gallery}

Four parallel 1,200 bp backbones illustrate six specialized position helpers side by side:

- **`position_lanes_frame()`** maps six reading frames (`+1..+3`, `-1..-3`) supplied via `frame` onto fixed lanes.
- **`position_lanes_transcript()`** keeps exons sharing a `unit` column (`transcript_id`) on one isoform lane.
- **`position_lanes_group()`** partitions features by `by` into ordered lane blocks (`Core` vs. `Accessory`).
- **`position_lanes_manual()`** honours an explicit `lane` column, **`position_follow()`** locks domain highlights onto the resolved position of a named feature layer, and **`position_spread()`** separates tight point sites without mutating `pos`.

{{example:positions-lanes-gallery}}

## Bind labels to a subset of features {#anchors}

Assign a stable `feature_id` to every feature and name the feature layer (`id = ...`). Passing only a subset of rows to `geom_feature_label(..., layer = ...)` hides crowded names while keeping every underlying feature body intact on the backbone.

First select the two feature IDs to label; the full three-row table stays on the feature layer.

{{step:feature-subset-labels:names}}

Now render both layers — the unlabelled middle feature still occupies its true interval.

{{example:feature-subset-labels}}

## Control label layout and leaders {#placement-policy}

Use `label_layout_fixed()` for exact offsets in millimetres, or `label_layout_repel()` to push dense labels into non-overlapping exterior callout columns connected by `leader = "elbow"` or `"straight"` segments. For dense plasmid tuning see [dense circular maps](circular-density.md); for custom outlines see [Feature shapes](feature-shapes.md).
