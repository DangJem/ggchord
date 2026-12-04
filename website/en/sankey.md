A comparison has two roles: the sequence you ask about (the query) and the sequence you compare it with (the subject). Put the queries in a left-hand column and the subjects in a right-hand column. Then you can pick a reference on the left and follow just the bands leaving it. In this layout the widths come from genomic intervals, so read them against the ticks on their respective sequences.

## Follow one directed comparison {#draw}

Both references appear in each column. The single illustrative row connects A on the left to B on the right. The unused copies show where other endpoints could be placed.

{{example:views-sankey}}

Read the query and subject columns in that order. To draw B as a query with A as its subject, the input needs a row with those roles. The extra copies of the backbones alone supply no such observation.

## Compare two interval widths {#adapt}

The second pair spans A at 70–75 bp and B at 10–15 bp. Compare its 6 bp width with the 21 bp width of the first pair. Each end takes its width from its own interval.

{{example:first-sankey}}

## Separate the columns without moving source positions {#copies}

Use `column_gap` in `layout_sequences()` to change the distance between the columns in millimetres. When arrows and labels crowd each other at the edges, inspect the figure at its final size. The [four-reference case](case-sankey.md) shows annotations on repeated copies. Finish by [comparing all four coordinates](multi-sequence-views.md).
