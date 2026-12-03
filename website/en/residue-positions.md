An alignment span gives the bounds of a match. To inspect individual characters, start with an aligned string or a sequence whose source coordinates are known. The two excerpts below come from the installed Opuntia alignment and the OQ646790.1 reference FASTA.

## Find the first gap in an aligned FASTA {#gap}

These two rows show only columns 338–348 of the installed alignment. The script reads the full file and displays columns 341–345 of the first row. Its column 343 is a gap with no source position. T in column 344 is base 343 of that fragment.

```text
>gi|6273285|gb|AF191659.1|AF191
CCTAA-TGATC
>gi|6273287|gb|AF191661.1|AF191
CCTAT-GATCC
```

{{example:alignment-gaps}}

The file supplies fragment strings. Without a genomic start and strand, the reader reports `source_scope = "fragment"`. For coordinates on a complete genome, provide the known source identity, first nongap position and strand; a complete forward sequence can also be supplied for verification. See [the aligned FASTA reader](../../man/read_aligned_fasta.Rd).

## Query a position on a wrapped display {#query}

The 24 letters below are the forward-strand bases 11,006–11,029 of OQ646790.1, copied from `examples/fasta/OQ646790.1.fna`. Supply the first source base and strand, wrap every 12 columns and measure the registered plot. Use the same snapshot for both queries. [Source files and checksums](../../data-raw/website-data-sources.tsv).

{{example:wrapped-position-query}}

Source base 11,018 is column 13, the first character on the second line. The returned instance ID identifies the line for columns 13–24. For a source-to-column lookup on the data alone, [query the alignment table](../../man/map_alignment_position.Rd). [Explore the six-panel figure](case-fusion.md).
