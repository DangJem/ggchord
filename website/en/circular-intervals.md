Two features may overlap, and one feature may have several pieces. You need to know which event you are seeing before you count the arrows or measure their lengths. Start with two genes that share some bases. Then look at a single promoter that appears on both sides of the coordinate origin. In each case the source rows tell you which pieces belong together.

## Follow two arrows through an overlap {#directions}

On the 100 bp teaching ring, the two intervals share bases 32–40. Follow the tip of each arrow. The longer gene points towards increasing coordinates, and the shorter one towards decreasing coordinates. The separate lanes let you read both ends.

{{example:first-circular}}

## Follow a segmented annotation across base 1 {#origin}

The [pETDuet-1 map](plasmid-duet.md) records a T7 promoter at 5,404–5,420 bp and 1–2 bp. Enter both pieces in the `segments` column of one feature row. Its 19 bases meet across the origin. The outer bounds of that row span the whole 5,420 bp plasmid.

Inspect the two recorded pieces of this one promoter. One ends at 5,420 and the other starts at 1. On a circle those endpoints touch.

{{step:circular-split-origin:pieces}}

Run the complete drawing and look for a single feature crossing the top of the circle.

{{example:circular-split-origin}}

Trace the promoter from base 5,404 to 5,420, then continue directly at 1 and stop at 2. That gives 17 bases on one side and two on the other. Drawing just the smallest and largest coordinate as a continuous interval would turn those 19 bases into a full-plasmid annotation.

In the full circle this promoter occupies only a small mark close to twelve o’clock. Read the interval table when a short glyph is too small to measure on paper. Next, distinguish [ordinary sites and cut boundaries](circular-cuts.md).
