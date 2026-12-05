Pick a reference on the horizontal query axis and one on the vertical subject axis. Inside their rectangle, a dot marks the start of an identical nine-letter word in both forward sequences. A line marks a reported local alignment, or HSP. The sixteen rectangles compare the same four references in all ordered pairs, including each reference against itself.

## Two observations with different meanings {#inputs}

The four complete FASTA records underpin the points. The table `flagship_dotplot_example$word_matches` retains a matching pair when either start is at position 1, 41, 81 and so on, on its own sequence. Each pair appears once. Applying the same sampling rule to both axes keeps the point counts symmetric and the image readable. The 40,960 retained pairs include 25,308 between different references.

The second table, `flagship_dotplot_example$links`, contains the original 78 HSPs from the sixteen archived comparisons. These intervals and their identity values were reported by BLASTN. The longest HSP between different references spans 24,856 bp; 27 of the 65 cross-reference HSPs span less than 1,000 bp. A local alignment and a short exact word answer different questions about the same two sequences.

{{snippet:case-dotplot:inputs}}

Blue-green points are shaded by the number of displayed word matches in their own 1 kb by 1 kb square. A darker patch contains more nearby starts. The line colour gives HSP identity on the stepped scale marked at 0, 50, 80, 90, 95 and 100%. Each colour band spans its interval on that scale. Line width shows HSP length in bp. Alternating white and pale green rectangles separate the reference pairs. A plot made only of reported segments will have a different texture, as illustrated in the [MUMmer tutorial](https://mummer4.github.io/tutorial/tutorial.html).

{{snippet:case-dotplot:drawing}}

<a id="small-example"></a>

## Read the counts and the two rulers {#layers}

The horizontal and vertical rulers both preserve reference lengths. The 4,000 bp spaces separate references on the page. Each corner label counts the plotted word starts in that rectangle. The count includes dots hidden underneath other marks when the figure is reduced.

{{snippet:case-dotplot:axes}}

Look at the first two references. Exchanging the axes gives 2,624 matching word starts in both directions. The independent alignment runs reported seven HSPs in one direction and eight in the other.

{{step:case-dotplot:pair-count}}

<a id="reading"></a>

## Complete code and figure {#map}

The code uses the plotting tables bundled with the development version of ggchord and a 13 × 12 in canvas. The [step-by-step tutorial](dotplot.md#words) shows how two much shorter cactus sequences yield a dot at each pair of matching word starts.

{{example:case-dotplot}}

<a id="words"></a>
