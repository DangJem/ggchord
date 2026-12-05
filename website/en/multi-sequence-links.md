Suppose a comparison reports a match between two sequences named A and B. If the report gives a start and an end on each sequence, a ribbon can show both spans. If a row gives just one position on A and one on B, a line can connect the two sites. The examples below draw both kinds of record.

## Keep both interval spans {#intervals}

Read one row from left to right. `qaccver` and `saccver` identify the two reference sequences. `qstart` and `qend` bound the query interval on A, and `sstart` and `send` bound the subject interval on B. The coordinates are one-based and include both ends. On the circle below, follow one edge of the ribbon from A to B, then the other edge to read the full span.

{{example:first-chord}}

For example, the positions just before 20 and just after 40 on A are outside this match. The table establishes which two stretches correspond. To ask which individual letter at one end matches a letter at the other, you would also need the alignment columns within those stretches.

The first figure uses arcs to locate one pair. To compare two widths side by side, switch to straight, parallel rows with `coord_collinear()`. Keep the same reference lengths and first record. Add A 70–75 bp paired with B 10–15 bp. The first ribbon spans 40 − 20 + 1 = 21 bases on A and 21 on B; the second spans six at either end. Each end takes its width from its own interval. The space between the rows has no sequence coordinate. Two bands represent two records even where their paths cross.

{{example:paired-ribbons}}

## Join positions on the same references {#points}

For a pair of measured sites, supply their positions directly as `qpos` and `spos`. Here we use the lower of the two middle bases for an even-length interval. The midpoints of the first pair are 30 and 40. The second pair has midpoints 72.5 and 12.5, so the plotted positions are 72 and 12. Find these four integers in the example’s point table and read each line against the ticks at its two ends.

{{example:link-midpoints}}

Try to recover the original 21 bp and 6 bp widths from the lines alone. Each line preserves a single location on either side, so recovering a width requires the interval table. If your file already reports point coordinates, use those measured positions directly.

## Read the direction and identity of a connection {#evidence}

For a real alignment, read its query and subject strands from the record. A crossing on the page can change simply by reversing a displayed backbone. For percent identity, map the recorded value to a [ribbon fill scale](styling.md). For several matches merged into one envelope, [inspect the contributing records](evidence-operations.md#validate). When the same reference occurs in several windows, [select the display instance](multi-sequence-layout.md#instances) at each end.
