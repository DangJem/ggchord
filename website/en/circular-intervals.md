On a closed plasmid circle, two structural situations require special care: features that cross the coordinate origin (`L -> 1`), and dense multi-type annotations (promoters, terminators, origins, CDS) sharing limited interior ring space.

## Follow a segmented annotation across base 1 {#origin}

The [pETDuet-1 map](plasmid-duet.md) records a T7 promoter spanning `5,404–5,420 bp` and `1–2 bp`. Instead of distorting coordinates, enter both pieces in the **`segments`** list-column of one feature row so `ggchord` knows the two segments meet across base 1. Drawing just the smallest and largest coordinate (`1..5420`) as one naive interval would falsely wrap a 19 bp promoter around the entire plasmid.

Inspect the two recorded pieces of this one promoter — one ends at `5,420` and the next continues at `1`:

{{step:circular-split-origin:pieces}}

Run the complete drawing and look for the single feature crossing twelve o'clock cleanly:

{{example:circular-split-origin}}

## Shape presets and priority lanes on circular maps {#directions}

Circular plasmid maps distinguish feature types using shape as well as colour:

- **Directional intervals** (CDS, promoters, origins) use `shape = "arrow_block"` or `shape = shape_spec("arrow_flush", head_length = 1.6)` so arrowheads follow circular curvature smoothly.
- **Short regulatory marks** (RBS, operators, start codons) stay legible with `shape = "block"` or midpoint glyphs (`shape = "diamond"`, `"circle"`).
- **Priority lane packing**: pass `position = position_lanes(side = "inside", order = "priority")` and map `aes(position_priority = end - start + 1)` so long genes occupy the outer-most inner lane while shorter overlapping elements pack neatly inward — the exact technique used in the [pUC19 plasmid map](case-circular.md).

> **Further reading in Data and operations:** See [Feature shapes with `shape_spec()`](feature-shapes.md) and [Positions and labels](annotations.md).

Next: scan restriction sites and plot primers directly on circular plasmids in [Primers, sites and restriction cuts](circular-cuts.md).
