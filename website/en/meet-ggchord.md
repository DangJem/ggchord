ggchord is an R package for drawing what has been observed along and between sequences. You might know where a gene lies on a plasmid, where two genomes match, or how a measured signal varies along a chromosome. These are different observations, but they all have an address on a sequence. ggchord uses those addresses to put genes, matches and measurements into one frame of reference. Its name comes from the chord diagram with which the project began.

## How ggchord developed {#history}

**From a pair to a collection of observations.** Version 0.0.1 drew an alignment between two sequences. As soon as a third sequence could appear (0.0.2), a match needed to identify both of its partners. A gene, on the other hand, needed only one sequence and a location. By 0.1.0 the package accepted sequences, alignments and genes separately. You can still see the reason for that design on a sequence with ten genes and two matches. It has one length, ten feature records and two alignment records. You can add an eleventh gene without duplicating a match.

**From one plotting call to a grammar of layers.** In 0.3.0 the sequence backbone, ribbon, gene and axis became distinct parts of a plot. Versions 0.9.0 and 0.11.0 developed that idea within the ggplot2 framework. Each layer could read its own rows, and a scale could explain how a value became a colour. That independence matters when, for example, you want to label just three of ten genes. All ten genes can stay in the feature layer while the label layer reads three rows.

**From one shape to several ways of asking a question.** The 0.13.1 circular maps made it possible to read genes and cuts around one molecule, including across the join between its last and first bases. Version 0.14.0 laid sequences out in parallel rows, making gene order and the ends of matching regions easier to compare. Version 0.15.0 brought file readers and quantitative tracks into this workflow. An interval could now carry a measured value alongside its position. A tall bar and a long gene answer different questions even when they occupy the same region.

**From an overview to a verifiable detail.** By 0.27.1, a figure could connect an overview to another panel at the corresponding source interval. The 0.28 series extended this to aligned letters, wrapped rows and magnified windows. Version 0.29.0 added ways to follow an observation through the drawing and was the last GitHub release with the earlier API. This handbook covers the 0.50.0 development version. Its layers, coordinates, scales and position adjustments give those operations explicit homes. If you are reading code from an earlier release, [check its version](migration.md). The [release notes](../../NEWS.md) give the detailed chronology.

## What counts as evidence in a figure? {#ideas}

Suppose A is 100 base pairs long and B is 80. An alignment file says that bases 20–40 on A match bases 30–50 on B. Someone has already compared the sequences to obtain this result. To draw it, ggchord needs the two reference lengths and the two ends of the reported match. The endpoints alone cannot tell us which letter occurs at A's position 23. For a detail that shows letters, we also need the sequence or the aligned characters.

{{preview:guide-four-views}}

In the first panel, follow one edge of the ribbon from A to B, then come back along the other. The ribbon covers 21 bases at each end, counting the first and last bases. Find the same ends on the parallel rows, the spokes and the two columns. The rows make the order of positions easy to compare; the columns keep the query and its partner on opposite sides. The drawing changes with the question. All four versions still point to one row in the alignment table.

## How the parts of a ggchord plot work together {#origins}

**The reference supplies the ruler.** Give each sequence a name and its full length. An annotation refers to one ruler by name; a match refers to two. If the last gene on A ends at base 75, the ruler still extends to 100. This lets you distinguish an unannotated part of a sequence from the end of the molecule. The [data model](data.md) shows an actual row of each kind.

**Layers choose the marks, and scales explain them.** In the current API, `ggchord()` registers the references. Adding `geom_seq_arrow()` draws their backbones; adding `geom_link_ribbon()` gives a match its span at both ends. To colour a ribbon by the reported percentage of matching letters, `aes()` names the data column and a scale assigns colours to its values. The legend tells the reader how to read those colours. An independent gene layer can still use colour for strand. [Compare a fixed colour with a data mapping](layer-grammar.md#scales).

**The layout chooses where the ruler goes.** A coordinate system can lay the references on arcs or straight rows. Reversing the way B is displayed changes where its low and high numbers appear on the page. A gene at 12–20 on B still occupies those source positions and retains its biological strand. Similarly, moving a crowded gene name outwards moves the text while its leader can still point back to the gene. Keeping the source address separate from the printed position lets you follow the same observation into a detail panel.

## Where to go next {#questions}

If this is your first plot, [start with the two references and one ribbon](installation.md#layers). That lesson gives the complete R code, shows the result and explains how to save it. If you already have data, [identify what one row of your file records](formats.md) before choosing a view.

| Your question | A place to start |
| --- | --- |
| Do corresponding regions occur in the same order? | [Compare parallel sequences](collinear.md) and trace two bands along their ticks. |
| Where are the genes and cut sites on one molecule? | [Read a circular map](circular.md) from its origin around the ring. |
| Which observed alignments run in opposite directions? | [Read a dot plot](dotplot.md) using the direction of both axes. |
| Which letters occur in a small region of the overview? | [Learn how Fusion links views](fusion.md), then [open a character window](fusion-characters.md). |
