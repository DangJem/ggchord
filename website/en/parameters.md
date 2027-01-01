The first example labels two sequence arcs. Its reference table names them A and B. Suppose the label on A needs 18 mm of clearance while the label on B needs 4 mm. Giving each distance a name lets the layout select it for the right arc even if you change the sequence order. Later examples use the same idea for radii, windows and strands.

## Place two labels by name {#named-label}

References A and B keep their backbone radii. In the fixed label layout, set the distance to 18 mm for A and 4 mm for B. Find each label and trace it back to its own backbone. The two numbers change the clearance of the names while the sequence lengths and arc radii stay fixed.

{{example:flex-labels}}

## Set the radius for one or all references {#scalar}

<span id="recommendation"></span>

| Value for `radius` | What it matches |
| --- | --- |
| `0.72` | Every displayed backbone. |
| `c(B = 0.72)` | Only B moves to radius 0.72. |
| `c(1, 0.72, 1)` | The second of three displayed positions moves inward. |

{{example:flex-radius}}

## Reorder references and override an instance {#reorder}

<span id="vector"></span>
<span id="compatibility"></span>

Both panels reorder A, B, C to B, A, C. The named value still moves B inward on the left. The unnamed vector moves the second slot, now A, inward on the right. For sequence layouts that accept `list(source = ..., instance = ...)`, an exact instance ID overrides the source value for that copy. Position adjustments that support keyed lists use `list(default = ..., sequence = ..., instance = ...)`. Check the parameter before moving a list between these functions.

Inspect the numbering of the displayed slots before drawing. Slot 2 now belongs to A, while the name B still identifies B in slot 1.

{{step:flex-radius-order:order}}

Run both radius settings against the same backbones. Compare the reduced arc in the two panels.

{{example:flex-radius-order}}

Now use two displayed copies of a single reference. A is 100 bp long. The first window stops at 40, so only its far end was cut. The last window starts at 61, so only its near end was cut. Check the two addresses before changing their appearance.

{{step:flex-window-breaks:windows}}

Name just the last instance in both settings. Its break mark grows to 4 mm and its label moves to the negative side of the local path. The first copy keeps a 2 mm mark and a label on the positive side. Read the two marks independently of the direction of the sequence arrow. On a copy cropped at both ends, both marks take that copy’s size.

{{example:flex-window-breaks}}

For fixed feature labels, `side = c("+" = "positive", "-" = "negative")` can follow biological strand even when a view is reversed. Reference names and instance IDs remain available for fixed sequence and site labels; their rows have no feature strand. [Fixed label placement](../../man/label_layout_fixed.Rd) · [Mark cropped ends](../../man/geom_seq_break.Rd)

## Put signed offsets and physical widths on the correct layer {#strand}

<span id="genes"></span>
<span id="lists"></span>
<span id="width"></span>

On R, the plus-strand gene at 15–30 has an offset of 5 mm and thickness of 2 mm. The minus-strand gene at 55–75 has an offset of −9 mm and thickness of 5 mm. One gene layer does both jobs. Pass the recorded offset column to `position_offset(offset_mm)`. Set `thickness = c("+" = 2, "-" = 5)` on that layer to give the two strands different physical widths. To select the side from strand automatically, use `position_lanes_strand()`.

{{example:flex-strand}}

## Check the key when a value has no effect {#invalid-radius}

The only reference is A. Giving its radius the key `"+"` makes the layout report an unknown key. Use the reference ID when naming a backbone radius.

{{example:flex-radius-error}}

## Unified side vocabulary across coordinates {#sides}

Across all coordinate systems, `side` resolves to two canonical normal directions (`"positive"` and `"negative"`) with geometry-friendly aliases:

| Canonical side | Horizontal `coord_collinear()` | Circular `coord_chord()` / `coord_circular()` | Vertical `coord_collinear(axis = "y")` |
| --- | --- | --- | --- |
| `"positive"` | `"above"` / `"top"` | `"outside"` | `"right"` |
| `"negative"` | `"below"` / `"bottom"` | `"inside"` | `"left"` |

## Match the setting to the mechanism {#scope}

For example, to keep your sequence backbones but hide their position guides, add `scale_seq_continuous(guide = "none")`. To show the guide for A alone, use `scale_seq_continuous(guide = guide_seq_axis(sequences = "A"))`. Both examples adjust a guide shared by the plot. To move just one backbone or a particular label, use the keyed settings above. Dot plots use their ordinary x and y position scales for the two axes.

<span id="labels"></span>
<span id="check-result"></span>

| Adjustment | Scope and unit |
| --- | --- |
| Arc radius, curvature or angular gap | Sequence layout; use a named reference where it applies. |
| Dot plot orientation and gap | Each axis uses its own order; orientations are 1 or −1 and gaps use source units. [Axis settings](../../man/layout_dotplot.Rd). |
| Fixed placement, clearance and lane spacing | Consult the exact parameter on the [Position family](../../man/position_offset.Rd); physical spacing is in mm. |
| Feature colour or a measured signal | Map the data column and configure a visual scale. [Layer grammar](layer-grammar.md). |

The [API reference](../../man/) marks support next to the individual argument. Read that entry before applying a format from one parameter to another.
