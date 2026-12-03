Decide whether one input row describes two locations, a local alignment, or a member of a family. Each carries different evidence for drawing a connection.

## Inspect the first BLAST alignment {#alignments}

The installed tabular BLAST file records local matches of MT108731.1 against MT118296.1. The first line has a query interval of 26,298–51,139 bp and subject interval of 7,121–31,959 bp, with 98.612% identity. Use the full reference lengths from a separate table when they are absent from the file.

{{example:installed-blast}}

## Separate strand from ordered coordinates {#reverse}

`read_blast()` preserves the four original endpoints as `source_qstart`, `source_qend`, `source_sstart` and `source_send`. The plotting endpoints increase on each reference, while `qstrand` and `sstrand` carry the directions. In PAF, orientation is stored separately from the half-open boundaries. Inspect the first reverse-strand target in a real PAF file below.

{{example:reader-reverse-paf}}

The raw target bounds 7,862 and 17,357 convert to 7,863–17,357 inclusive; the minus strand is retained. Pass individual HSPs to a [dot plot](dotplot.md). Block ranges read using [chain](../../man/read_chain.Rd) and [delta](../../man/read_delta.Rd) are available as `links$chain` and `links$delta`, respectively. The chain reader requires Biopython; the delta reader requires the MUMmer show-coords executable. For explicitly paired intervals, [BEDPE](../../man/read_bedpe.Rd) preserves the input pairing.

## Inspect group membership before constructing pairs {#members}

The first group in this plant dataset has four members. A membership table supplies their IDs and file lines. To draw links you also need each feature's location and a documented decision about which members to connect.

{{example:installed-members}}

[Validate and aggregate evidence](evidence-operations.md) · [Connect intervals and points](multi-sequence-links.md)
