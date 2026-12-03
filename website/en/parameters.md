A single setting can apply to every reference, while a named value can follow a particular accession through a reordering. Use the parameter's documented matching rule and unit. A radius is a ratio, an angular gap is in degrees, and a physical offset is measured in millimetres.

## Change a single label {#named-label}

References A and B keep their backbone radii. Set the fixed label offset to 18 mm for A and compare its distance from the backbone with the default on B.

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

Both panels reorder A, B, C to B, A, C. The named value still moves B inward on the left. The unnamed vector moves the second slot, now A, inward on the right. For settings that accept `list(source = ..., instance = ...)`, an exact display instance ID overrides its source value for that copy.

{{example:flex-radius-order}}

## Put signed offsets and physical widths on the correct layer {#strand}

<span id="genes"></span>
<span id="lists"></span>
<span id="width"></span>

On R, the plus-strand gene at 15–30 has an offset of 5 mm and thickness of 2 mm. The minus-strand gene at 55–75 has an offset of −9 mm and thickness of 5 mm. Map the signed offset to `position_offset` with `position_feature_offset()`. To select the side from strand automatically, use `position_feature_by_strand()`.

{{example:flex-strand}}

## Check the key when a value has no effect {#invalid-radius}

The only reference is A. Giving its radius the key `"+"` makes the layout report an unknown key. Use the reference ID when naming a backbone radius.

{{example:flex-radius-error}}

## Match the setting to the mechanism {#scope}

<span id="labels"></span>
<span id="check-result"></span>

| Adjustment | Scope and unit |
| --- | --- |
| Arc radius, curvature or angular gap | Sequence layout; use a named reference where it applies. |
| Dot plot orientation and gap | Each axis uses its own order; orientations are 1 or −1 and gaps use source units. [Axis settings](../../man/layout_dotplot.Rd). |
| Fixed placement, clearance and lane spacing | Consult the exact parameter on the [Position family](../../man/position_feature_offset.Rd); physical spacing is in mm. |
| Feature colour or a measured signal | Map the data column and configure a visual scale. [Layer grammar](layer-grammar.md). |

The [API reference](reference.md) marks support next to the individual argument. Read that entry before applying a format from one parameter to another.
