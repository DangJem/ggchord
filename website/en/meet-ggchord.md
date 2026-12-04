Suppose you have two DNA sequences called A and B. Someone has already compared their letters and found a match: bases 20–40 on A align to bases 30–50 on B. You want to show where that match sits in each sequence. Does it take up most of A? Does it lie near the beginning of B? ggchord takes a result like this and draws it in the context of the surrounding sequences.

## Read one match {#ideas}

Start with the two names and their lengths. A has 100 base pairs (bp) and B has 80. Picture a numbered strip for each sequence, with a tick for every base. Lay a finger along A from tick 20 to tick 40. On the other strip, do the same from 30 to 50. Each finger covers 21 bases because the first and last bases both count.

Now follow the band in the first panel below. Its ends cover exactly those two stretches. The arcs underneath continue on either side: those extra lengths show how much of each sequence lies outside this particular match. The band is one observation. It gives the location and extent of the alignment; to read the actual DNA letters you would also need the sequences.

{{preview:guide-four-views}}

Look for that same band on the straight rows. It is easier to compare where the intervals start on two numbered lines. The spokes put each sequence on its own axis around a centre. The columns place the sequence used as the query on the left and its comparison partner on the right. All four panels can be drawn from the same two lengths and the same match.

## Turn the record into a figure {#origins}

In R, the numbered strips come from a **reference table**. It has one row per sequence. The match comes from a second table: a single row names both sequences and gives both pairs of endpoints. You can register the references with `ggchord()`, draw their backbones with `geom_seq_arrow()`, and draw the matching region with `geom_link_ribbon()`. Each call that draws something adds a **layer**. A coordinate system such as `coord_chord()` determines the path of the backbones on the page.

Suppose you also know about a gene at bases 60–75 on A. That observation has one location on one sequence, so it gets its own feature row. Add a gene layer and look along A in the direction of increasing coordinates: the ribbon ends at 40, then the gene starts at 60. The same two tables still locate the match. You can now ask where genes lie relative to it. [Build up this figure in three steps](chord.md).

## Choose a route through the handbook {#questions}

| If you want to… | Start here |
| --- | --- |
| Run the two-sequence example and save the plot | [Get started](installation.md) includes the complete R code and both small input tables. |
| Compare the order of matches on several sequences | [Parallel rows](collinear.md) puts the intervals on straight axes. |
| Locate a gene, a cut site or a measurement on one molecule | [Single-sequence circular maps](circular.md) starts with a ring whose last base meets its first. |
| See which local alignments run in the same or opposite directions | [Alignment dot plots](dotplot.md) draws each alignment segment on a pair of axes. |
| Show the individual letters inside a region of a larger figure | [Fusion](fusion.md) connects the overview and a detail assembled from the recorded observations. |

## How these views grew out of the first chord diagram {#history}

The first ggchord (0.0.1) drew a pairwise alignment. Version 0.0.2 brought several sequences into the same drawing. By 0.1.0, lengths, alignments and gene annotations could be supplied separately. Version 0.3.0 made the backbone, ribbon, gene and axis distinct layers. This is the origin of a useful habit in the current package: add one kind of observation at a time and check where it lands.

Later versions followed different questions. The 0.13.1 circular map addressed annotations on one molecule. Version 0.14.0 added parallel rows for comparing gene order. By 0.27.1, dot plots, radial views and Fusion offered ways to examine individual alignments and linked panels. The 0.28 series extended local views to wrapped character alignments and identified source windows. The last GitHub release using the earlier API was 0.29.0. This handbook uses the 0.50.0 development API. [Project information and sources](about.md).
