In an alignment, a column is a place to compare two strings. A letter in that column uses a position in its source sequence. A gap holds the column open but uses no source position. One gap is enough for the column number and base number to diverge. Start with a short excerpt that contains one. Then use a second excerpt whose genomic origin is known to locate a base even after the display wraps onto another line.

## Find the first gap in an aligned FASTA {#gap}

These two rows show only columns 338–348 of the installed alignment. The script reads the full file and displays columns 341–345 of the first row. Its column 343 is a gap with no source position. T in column 344 is base 343 of that fragment.

```text
>gi|6273285|gb|AF191659.1|AF191
CCTAA-TGATC
>gi|6273287|gb|AF191661.1|AF191
CCTAT-GATCC
```

{{example:alignment-gaps}}

The reader returns an alignment you can print as named, gapped rows. Slice it first, then use `alignment_cells()` to inspect individual positions in that window. The displayed `col` still counts columns in the original alignment. The gap in column 343 has no `pos`; the next letter consumes position 343 of the ungapped fragment. [Read aligned FASTA](../../man/read_aligned_fasta.Rd).

## Compare one row with the others {#compare}

In this short example A, B and C are illustrative aligned strings. Keep columns 2–8 in the original order. With `geom_alignment(reference = "A")`, a middle dot marks agreement with A. Differences and gaps retain their characters. To see every letter, leave the reference unspecified.

{{example:alignment-compare-rows}}

The consensus row gives each visible sequence one vote per column. A unique most frequent nongap letter wins. In column two, C, T and G tie, so the consensus shows `+`. Columns three and six contain only gaps and show `-`. The conservation bars report the largest nongap letter count divided by all three sequences. Neither summary creates another biological sequence. [Backbone residue layers](../../man/geom_residue.Rd).

## Query a position on a wrapped display {#query}

The 24 letters below are the forward-strand bases 11,006–11,029 of OQ646790.1, copied from `examples/fasta/OQ646790.1.fna`. Supply the first source base and strand, wrap every 12 columns and measure the registered plot. Use the same snapshot for both queries. [Source files and checksums](../../data-raw/website-data-sources.tsv).

Draw the aligned rows with `geom_alignment()` and set `coord_alignment(line_width = 12)` to wrap the grid after column 12. Find the first cell on the second line. Its alignment column is still 13 although it is back on the left edge.

{{step:wrapped-position-query:wrapped}}

Ask the measured plot for source base 11,018. Its instance ID identifies the displayed row. The last call in the complete script uses that returned ID to query this particular copy again.

{{step:wrapped-position-query:instance}}

Run the complete lookup and check the returned status together with the source position and display instance.

{{example:wrapped-position-query}}

Source base 11,018 is column 13, the first character on the second line. The returned instance ID identifies the line for columns 13–24. For a source-to-column lookup on the data alone, [query the alignment table](../../man/map_alignment_position.Rd). [Explore the six-panel figure](case-fusion.md).
