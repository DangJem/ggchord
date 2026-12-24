Put A and B on both axes. The two query references and two subject references create a 2 × 2 matrix of four cells. Which cells receive a segment depends strictly on the ordered `(seq_id, seq_id2)` pairs present in your link table.

## Use full reference domains on both axes {#domains}

Each axis contains A (`100 bp`) followed by B (`80 bp`), separated by a `5 bp` display gap (`x_gap = 5`, `y_gap = 5`). Because the single alignment row has query `A` and subject `B`, its segment lands exclusively in the `(A, B)` cell.

{{example:dotplot-observed-pairs}}

Trace the segment straight down to the horizontal axis (A) and straight across to the vertical axis (B). Swapping `seq_id` and `seq_id2` would send you to the `(B, A)` cell instead: one table row always produces one segment in one ordered comparison.

## Interpret blank cells from your input {#empty}

Only `A -> B` has a supplied row here, so `B -> A` and both self-comparisons (`A -> A`, `B -> B`) remain empty. Filtering with `filter_ggchord_links()` can also empty a cell — check row counts grouped by `(seq_id, seq_id2)` before and after filtering whenever an expected diagonal disappears.

## Move between the matrix and its data {#readout}

To inspect the exact aligned bases and gaps inside an HSP diagonal, switch to `coord_grid()` or see [Character positions and alignments](residue-positions.md).

Next: group multi-sequence matrices by clade, tune k-mer word length, and stack marginal quantitative tracks above a dot plot with `ggchord_fusion()` in [Grouped matrices, k-mer tuning and marginal tracks](dotplot-tracks.md).
