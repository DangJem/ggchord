How many local matches were actually supplied for a particular pair of genomes? This figure uses the horizontal axis to choose a query and the vertical axis to choose its subject. Four references on each axis make sixteen cells. Each supplied local alignment (HSP) draws one segment in exactly one cell. The numbers printed inside the cells let you check what you see, including where several segments are close enough to overlap. If a cell is hard to interpret, [read the two endpoints of a single segment](dotplot.md#draw) before comparing counts across this matrix.

## Keep one row for each alignment {#inputs}

The script uses `flagship_dotplot_example$links` and `flagship_dotplot_example$cell_labels`. The latter records the counts and label positions for a 4,000 bp gap. Recompute the label positions if you change axis order or spacing. Summary envelopes used for ribbons lack the per-HSP endpoint evidence required by this plot.

Use the reference lengths to set both axis ranges and the original HSP table for the segments. The geometries use each pair of ordered intervals and their strands. Identity supplies colour and alignment length supplies line width.

{{snippet:case-dotplot:inputs}}

Here is the layer that converts the table to visible evidence. Each original row yields one segment. Its colour and width can vary independently even when two segments overlap in one cell.

{{snippet:case-dotplot:drawing}}

<a id="small-example"></a>

## Place the cell counts and reference ticks {#layers}

After each full reference the drawing reserves a 4,000 bp plotting gap. The next reference therefore starts one plotting unit after the accumulated lengths and gaps. The code labels the first and last base of each block in its own coordinates and centres the accession on that block. A separate count table supplies all sixteen cells, including the zeros.

{{snippet:case-dotplot:axes}}

Locate one ordered pair in the count table. Read the query on the horizontal axis and the subject on the vertical axis. The number in that cell should agree even if some plotted segments overlap.

{{step:case-dotplot:pair-count}}

<a id="reading"></a>

Look at the MT108731.1 column and MT118296.1 row. Its seven segments represent seven HSPs. The transposed cell is empty because this input provides one direction of each comparison. Colour shows percent identity and line width shows alignment length.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord 0.50.0. The figure shown below uses a 13 × 12 in canvas at 144 dpi.

{{example:case-dotplot}}
