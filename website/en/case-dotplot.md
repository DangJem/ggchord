What does a genome match when you compare it with each of the other three, or with itself? Choose the query on the horizontal axis and its subject on the vertical axis. Four choices on either axis give sixteen cells. One segment represents one reported local alignment (HSP). The number in the corner counts every HSP, including segments that overlap. To practise reading one segment, [follow its two endpoints](dotplot.md#draw).

## Keep one row for each alignment {#inputs}

We compared the four bundled FASTA records in all sixteen query–subject combinations with BLASTN 2.16.0+ (megablast). The 78 reported alignments and their endpoints are already in `flagship_dotplot_example$links`. Its `cell_labels` table gives the count in each cell and where to print it for the 4,000 bp plotting gap. Recalculate these positions if you change reference order or gap size.

Use the reference lengths to set both axis ranges and the original HSP table for the segments. The geometries use each pair of ordered intervals and their strands. Identity supplies colour and alignment length supplies line width.

{{snippet:case-dotplot:inputs}}

Here is the layer that converts the table to visible evidence. Each original row yields one segment. Its colour and width can vary independently even when two segments overlap in one cell.

{{snippet:case-dotplot:drawing}}

<a id="small-example"></a>

## Place the cell counts and reference ticks {#layers}

A genome has its own numbering, starting at 1. Here the four references share one axis. We leave a 4,000 bp plotting gap after each block so its endpoint is easy to distinguish from the start of the next reference. The code places ticks at the first and last base and centres the accession over its own block.

{{snippet:case-dotplot:axes}}

Read the four counts for the first two references. Two rows in this table compare a reference with itself. The other two swap query and subject. Each count comes from its own run.

{{step:case-dotplot:pair-count}}

<a id="reading"></a>

MT108731.1 as query against MT118296.1 gives seven HSPs. Swapping their roles gives eight, so copying the first cell across the diagonal would miss an alignment. Each of the four self-comparisons includes a full-length, 100% identity line. Where a sequence also matches another part of itself, its diagonal cell contains additional shorter segments.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord 0.50.0. The figure shown below uses a 13 × 12 in canvas at 144 dpi.

{{example:case-dotplot}}

## Compare a dense word-match plot {#words}

The matrix contains 65 HSPs outside its diagonal cells. The longest of these spans 24,856 bp, and 27 span fewer than 1,000 bp. At whole-genome scale those short segments occupy very few pixels. The four full-length self-matches are much easier to see. A segment view like the one produced by mummerplot shows the extents of reported alignments. [MUMmer tutorial](https://mummer4.github.io/tutorial/tutorial.html)

For a closer look at individual matches, compare two short Opuntia records from the bundled Biopython alignment. Each of the 3,572 dots below marks the start of the same five-letter word on both forward strands. The long diagonal and its scattered neighbours are visible together. The two figures use distinct data sets and units of evidence. [Read the word-matching example](dotplot.md#words)

{{example:dotplot-word-matches}}
