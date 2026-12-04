Imagine laying two printed genomes side by side. A colleague has marked a stretch where their letters match. You can put a finger on either end of the match, but it takes a moment to find the same stretch on the other sheet. ggchord began with a drawing for this situation. It bent the two sequence rulers into arcs and joined the matching stretches with a ribbon. The chord in the package name comes from that first view.

## Why a figure needs a sequence and an observation {#history}

In the first version, 0.0.1, every match joined the same two sequences. Adding a third sequence raised a question that the original drawing could leave implicit. Which pair does this ribbon join? A gene raised a different question. It occupies an interval on just one sequence. By 0.1.0, sequences, matches and genes could be supplied separately.

That distinction is still a good way to read a figure. A sequence has a name and a length. A gene has a position on it. A match has a position on each of two partners. If a new gene is found tomorrow, you can add one observation to the gene table. The lengths and the recorded matches still describe the same molecules.

## Follow one match through four views {#ideas}

Take a small teaching example. Sequence A is 100 base pairs (bp) long and B is 80. A comparison has reported a match between positions 20–40 on A and 30–50 on B. The endpoints are inclusive, so the match covers 21 bases on each reference. Those two lengths and four endpoints are all the data used for the rulers and the ribbon in the four views below.

{{preview:guide-four-views}}

Start with the chord view. Follow one edge of the ribbon from A to B, then return along the other. In the parallel rows it is easier to see how much of each sequence lies on either side of the match. The radial view places the rulers on spokes, while the two-column view puts the query and its partner on opposite sides. You can point to the same two stretches in all four pictures. The figure links to the code for drawing them.

There is also a question none of those four numbers answers. Which letter is at position 23 on A? For that you need the sequence itself. To read two sequences one aligned column at a time, you also need to know where the alignment places gaps. That distinction becomes important when you [follow a match into a character-level detail](fusion-characters.md).

## Read a short plotting expression {#origins}

The example below draws the parallel-row view. In the first table, `accver` names the sequence and `length` gives its full extent. In the second, the fields beginning with `q` give the query and its interval. The fields beginning with `s` do the same for its partner.

```{.r}
library(ggchord)

seqs <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40,
                  saccver = "B", sstart = 30, send = 50)

ggchord(seqs) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit) +
  coord_collinear()
```

Read the last four lines as four decisions. First register the two rulers. Draw each as an arrow, add a ribbon for the row in the match table, then lay the rulers out in parallel. Replace just the last line with `coord_chord()` to bend them into arcs again. The recorded endpoints remain 20–40 and 30–50. A gene layer could read a third table, and a label layer could select just the genes you want to name.

Other decisions can wait until they affect what you want to say. With many matches, for example, you might want colour to show the reported percentage of identical letters. A mapping in `aes()` selects that column. A scale assigns colours and supplies the legend that lets a reader interpret them. The [layer guide](layer-grammar.md#scales) works through that choice with an example.

## What a change of scale brings into view {#detail}

A ribbon can draw your attention to a region, but you may then want to know which genes it contains. The circular maps in 0.13.1 let readers follow features around a single molecule, including a gene that crosses the join between its last and first bases. The parallel rows in 0.14.0 make it easier to compare gene order between references. The quantitative tracks in 0.15.0 add another kind of observation, such as how a measurement varies along the same sequence.

By the 0.27.1 release, one figure could connect an overview to a panel showing the corresponding source interval. The 0.28 series added aligned letters and magnified character windows. This is how to read the [six-panel comparison](case-fusion.md). Start in the four-row overview, follow the selected region to its gene neighbourhood, then look at the sixty individual bases in the final panel. Each change of scale calls for a different level of evidence.

This handbook uses the API of the 0.50.0 development branch. The last GitHub release with the earlier API was 0.29.0. When reading an older analysis, [check its version](migration.md) to find the matching documentation. The [release notes](../../NEWS.md) record the individual changes.

## Choose a chapter by the question you have {#questions}

For a first session in R, [draw and save the two-sequence example](installation.md#layers). If you already have a data file, [identify what one row records](formats.md). A file of sequence lengths, a table of features and a table of matches each open a different starting point.

| Your question | Where to start |
| --- | --- |
| Do two genomes carry corresponding genes in the same order? | [Lay the sequences out in parallel](collinear.md) and follow the ribbons between them. |
| Where are the features and cut sites on one molecule? | [Read a circular map](circular.md) from its origin around the ring. |
| Do matching stretches run in the same direction on both sequences? | [Read a dot plot](dotplot.md) against its query and subject axes. |
| How can a reader find the detail shown in an inset? | [Connect an overview and a detail](fusion.md) by their source coordinates. |
