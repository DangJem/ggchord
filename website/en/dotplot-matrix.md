Four references on each axis give sixteen ordered pairs of accessions. Which of those cells should contain a line? Answer from the observed query–subject pairs before interpreting the image.

## Use the full reference domains on both axes {#domains}

The example selects all four references on both axes and leaves a 4,000 bp display gap between blocks. The 32 input HSPs occur in six ordered pairs. Read the query from its x block, then the subject from its y block.

{{example:dotplot-observed-pairs}}

## Interpret blank cells from the input {#empty}

The bundle contains neither self-comparisons nor the reciprocal records for the six observed pairs. Empty cells therefore record the absence of supplied HSPs for those ordered pairs. Filtering may create further empty cells. To check one, count source rows with the exact query and subject accessions before and after the filter.

## Move between the matrix and its data {#readout}

The [full matrix with cell counts](case-dotplot.md) prints the number of records in each cell. A reference sequence gives the letter at a position on its own axis. To see which bases align or where a gap occurs within an HSP, use the alignment columns for that match. Its endpoints alone do not record that information. See [residue positions](residue-positions.md).
