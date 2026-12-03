In a two-column interval diagram the left side identifies the query and the right identifies the subject. Every ribbon has a coordinate span on both sides.

## Follow one directed comparison {#draw}

Each phage appears in both columns. The first input row connects MT108731.1 on the left to MT118296.1 on the right. The unused copies identify available display positions; they do not supply reciprocal observations.

{{example:views-sankey}}

## Compare three interval widths {#adapt}

Keep the other two HSPs for that ordered pair. The longest interval covers roughly 25 kb per side; the shortest covers 302 bp per side. Each width comes from its local source interval. A flow amount or a frequency would require separate measurements.

{{example:first-sankey}}

## Separate the columns without moving source positions {#copies}

Use `column_gap` in `layout_sequences()` to change the distance between the columns in millimetres. When arrows and labels crowd each other at the edges, inspect the figure at its final size. The [four-reference case](case-sankey.md) shows annotations on repeated copies. Finish by [comparing all four coordinates](multi-sequence-views.md).
