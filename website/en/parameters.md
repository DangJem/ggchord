A single setting can apply to every reference, while a named value can follow a particular accession through a reordering. Use the parameter's documented matching rule and unit. A radius is a ratio, an angular gap is in degrees, and a physical offset is measured in millimetres.

## Change a single label {#named-label}

The two genomes keep the same backbone radii. Set the fixed label offset to 18 mm for MT108731.1. Compare its new distance from the backbone with the other label.

{{example:flex-labels}}

## Set the radius for one or all references {#scalar}

<span id="recommendation"></span>

| Value for `radius` | What it matches |
| --- | --- |
| `0.72` | Every displayed backbone. |
| `c("MT118296.1" = 0.72)` | One named reference. The others use the usual radius. |
| `c(1, 0.72, 1, 1)` | The second of four ordered positions changes. |

{{example:flex-radius}}

## Reorder references and override an instance {#reorder}

<span id="vector"></span>
<span id="compatibility"></span>

Both panels use the same new order. The named radius follows MT118296.1. The unnamed vector follows slot two, now occupied by MT108731.1. For a parameter that accepts `list(source = ..., instance = ...)`, apply a default by source and override a particular displayed copy under its exact instance ID. An instance-specific value has priority there.

{{example:flex-radius-order}}

## Put signed offsets and physical widths on the correct layer {#strand}

<span id="genes"></span>
<span id="lists"></span>
<span id="width"></span>

The script reads each CDS strand and derives an offset column in millimetres. For OR222515.1 the positive and negative records use 5 and −9 mm. The two layers map `position_offset` using `position_feature_offset()` and set different fixed thicknesses. To let the strand itself determine the placement side, use `position_feature_by_strand()`.

{{example:flex-strand}}

## Check the key when a value has no effect {#invalid-radius}

A backbone has a reference ID. The strand symbols in this radius example are interpreted as IDs, so the layout reports the unknown keys. Verify names against the selected references before changing their order.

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
