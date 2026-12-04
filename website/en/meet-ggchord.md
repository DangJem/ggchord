Two assemblies share a long aligned region. Where does it lie in each genome, and which genes fall inside it? ggchord began with this kind of question. A chord diagram can show both complete references and both ends of the match. The same records can also be read along parallel rows, on radial spokes or in two opposing columns.

## From a pairwise alignment to linked figures {#history}

The first ggchord (0.0.1) drew a chord diagram for a pairwise alignment. Version 0.0.2 put several sequences in one drawing. By 0.1.0, sequence lengths, alignments and genes were supplied separately. This let a reader turn a reference around for comparison while retaining its recorded coordinates.

Version 0.3.0 split the drawing into layers for backbones, ribbons, genes and axes. Later releases made colour scales and guides independent parts of the plot. Two new reading tasks followed. The 0.13.1 circular map located and labelled features on one molecule. The 0.14.0 collinear view put several references on parallel rows, making the order and orientation of matching regions easier to compare.

The work leading to 0.27.1 added dot plots, radial views and Fusion. A dot plot locates an individual alignment on two axes. Fusion lets a reader start with an overview and follow a known source interval into a different view. The 0.28 series extended this to wrapped character matrices and precisely located detail windows.

Version 0.29.0 was the last GitHub release using the earlier API. This handbook follows the 0.50.0 development version. A figure now starts by registering complete references with `ggchord()`. Each layer receives its own observations, the layout arranges the references, and the coordinate system projects them. This separation lets the [four-view comparison](multi-sequence-views.md) reuse the same interval pair in four drawings.

## What a sequence figure is built from {#ideas}

A reference gives a sequence its name, length and coordinate unit. An observation records something at a location, such as a gene, a measurement in a window or a match to another sequence. Each layer selects and represents one set of observations. A layout arranges the references and their annotations. A coordinate system gives them a visible path. Colour and legends let the reader follow the same category or quantity across the figure.

<div class="sequence-workflow">

1. Identify the reference and its observations.
2. Give each observation a layer and a visual meaning.
3. Arrange features and project their coordinates.
4. Read the finished figure and trace a mark to its source.

</div>

In the four panels below, look for the band joining the longer reference to the shorter one. Its shape changes from panel to panel. Its ends always span A 20–40 bp and B 30–50 bp. This is why one observation table can answer several visual questions.

{{preview:guide-four-views}}

A reverse display makes the numbers along one backbone decrease from left to right. The original gene still occupies the same bases on the same biological strand. Keeping the source position beside the display position makes it possible to turn a figure around for reading and still recover its evidence.

## Four questions you can take to the figures {#questions}

| What you want to find | Where to begin |
| --- | --- |
| Which regions correspond across several references? | [Multi-sequence relationships](chord.md) follows one match from reference A to reference B. |
| What lies on a particular plasmid? | [Single-sequence circular maps](circular.md) starts with two intervals on a teaching ring and leads to the complete pUC19 map. |
| Where did the alignment program report matches, and on which strand? | [Alignment dot plots](dotplot.md) shows how to read one alignment segment on two axes. |
| Which bases are under this interval in an overview? | [Fusion](fusion.md) connects a named region to a separately readable detail panel. |

## Explore the evidence {#origins}

The [gallery](gallery.md) gives each complete figure a source, a selection rule and a reproducible drawing. An empty cell in an alignment matrix refers to the records supplied for that comparison. A letter in a detail view needs an actual sequence or character alignment. These distinctions matter when interpreting the examples with your own data.

Continue to [Get started](installation.md) to run the first figure, or read [project information and credits](about.md) for data and artwork sources.
