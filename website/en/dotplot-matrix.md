Put A and B on each axis. The two query references and two subject references give four cells. Which cells receive a segment depends on the ordered pairs in the table.

## Use the full reference domains on both axes {#domains}

Each axis contains A (100 bp) followed by B (80 bp), with a 5 bp display gap between blocks. The one illustrative alignment has query A and subject B. Locate the A block on x and the B block on y to find its segment.

{{example:dotplot-observed-pairs}}

Try tracing the segment straight down to the horizontal axis, and then straight across to the vertical axis. This identifies its cell without relying on a grid colour or a caption. Swapping the two names would send you to a different cell: one table row produces one segment in one ordered comparison.

The gap and the second copy of A on the other axis are display structure. A segment needs a pair with evidence on both axes. For a count, group by the ordered pair of accession names rather than by the position of a cell on the page.

## Interpret blank cells from the input {#empty}

Only A → B has a supplied row. B → A and both self-comparisons are empty. A filter can also empty a cell. To check one, count rows for that exact query and subject before and after filtering.

## Move between the matrix and its data {#readout}

The [full matrix with cell counts](case-dotplot.md) labels each cell with its number of plotted word matches. Its count table lists HSPs separately. A reference sequence gives the letter at a position on its own axis. To see which bases align or where a gap occurs within an HSP, use the alignment columns for that match. Its endpoints alone do not record that information. See [residue positions](residue-positions.md).
