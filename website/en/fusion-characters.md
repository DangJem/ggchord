How do you read a few bases on a reference that is tens of thousands of bases long? First locate the interval on a whole-genome backbone, then open a second panel with enough room to read the letters. Here we zoom from the complete 57,367 bp reference OQ646790.1 to bases 11,014–11,021.

## Load a reference with actual bases {#register}

The package's `genome_comparison_example$sequences` includes the complete DNA string for OQ646790.1. Keep the `sequence` column and declare the alphabet as `"DNA"` so the detail panel can read the bases from the reference. The printed summary leaves out the long string.

{{step:fusion-character-window:source}}

For your own FASTA, use [`read_fasta_lengths()`](../../man/read_fasta_lengths.Rd) with `sequence_unit = "bp"` and `keep_sequence = TRUE`.

## Draw the whole reference as a backbone {#overview}

Draw one backbone and a base-pair ruler. At this scale the ruler lets you locate a window on the genome. The individual bases are read in the detail panel.

{{step:fusion-character-window:overview}}

## Choose a short window in source coordinates {#zoom}

Select 11,014 through 11,021 on OQ646790.1, counting both endpoints. These eight positions are near the beginning of the positive-strand CDS WGH15551.1, which starts at 11,006. Pass the original reference name and positions to Fusion. [Find the same CDS in the six-panel study](case-fusion.md#inputs).

{{step:fusion-character-window:window}}

## Run the complete example {#complete}

`fusion_magnify_auto()` finds the interval on the backbone and takes the matching bases directly from the stored sequence. With `level = "residue"` and a one-column layout, the detail appears beneath the whole-reference view. The connector starts just after the 10,000 bp tick, at the requested interval. In the detail, read **ATCCAAGG** from left to right. Alternate tick labels sit on two lines so each base can be matched to its source position.

{{example:fusion-character-window}}

## Choose the right input and level {#fit}

Use `level = "auto"` when the available space should help decide whether to show letters or features. A reference name and interval endpoints alone cannot supply the letters. If you are starting with an existing alignment instead of an unaligned reference, [keep its alignment columns and source positions registered](residue-positions.md), including any gaps. To place letters directly along a backbone, see [`geom_residue()`](../../man/geom_residue.Rd).
