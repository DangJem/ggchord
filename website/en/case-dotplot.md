Pick a reference on the horizontal query axis and one on the vertical subject axis. A dot summarizes the matching nine-letter word starts in a bin. A line marks a reported local alignment, or HSP. The sixteen rectangles compare the same four references in all ordered pairs, including each reference against itself.

## Two observations with different meanings {#inputs}

The four complete FASTA records underpin the points. `find_kmer_matches()` computes all 952,368 pairs of forward nine-letter word starts. Rather than overplotting nearly one million raw dots, this flagship counts pairs in 1 kb by 1 kb bins and overlays the pre-binned summary grid with `geom_point()`; for routine unbinned k-mer plots on shorter sequences or larger `k`, pass `find_kmer_matches()` directly to `geom_dotplot_point()` without manual binning.

The second table, `flagship_dotplot_example$links`, contains the original 78 HSPs from the sixteen archived comparisons. These intervals and their identity values were reported by BLASTN. The longest HSP between different references spans 24,856 bp; 27 of the 65 cross-reference HSPs span less than 1,000 bp. A local alignment and a short exact word answer different questions about the same two sequences.

{{snippet:case-dotplot:inputs}}

Blue-green points are shaded by the total number of pairs in their bin. The line colour gives HSP identity on the stepped scale marked at 0, 50, 80, 90, 95 and 100%. Each colour band spans its interval on that scale. Line width shows HSP length in bp. Alternating white and pale green rectangles separate the reference pairs. A plot made only of reported segments will have a different texture, as illustrated in the [MUMmer tutorial](https://mummer4.github.io/tutorial/tutorial.html).

{{snippet:case-dotplot:drawing}}

<a id="small-example"></a>

## Read the cell counts and both axes {#layers}

The query and subject axes both preserve reference lengths. The 4,000 bp spaces separate references on the page. Each corner label counts all exact word-start pairs in that rectangle before binning.

{{snippet:case-dotplot:axes}}

Look at the first two references. Exchanging the axes gives 53,778 matching word starts in both orders. The independent alignment runs reported seven HSPs in one order and eight in the other.

{{step:case-dotplot:pair-count}}

<a id="reading"></a>

## Complete code and figure {#map}

The code uses the plotting tables bundled with the development version of ggchord and a 13 × 12 in canvas. The [step-by-step tutorial](dotplot.md#words) shows how two much shorter cactus sequences yield a dot at each pair of matching word starts.

{{example:case-dotplot}}

<a id="words"></a>
