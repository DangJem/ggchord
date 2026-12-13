Lay two strips of numbered paper on a table. Call them A and B. Colour boxes 20 to 40 on A and boxes 30 to 50 on B. Now join the two coloured stretches with a ribbon. Someone across the table can follow your finger from one stretch to its partner, even if they have never seen the original comparison. You have just drawn the idea behind ggchord.

In a genome, each numbered box stands for a letter in a sequence. A comparison program can tell you which stretches of two sequences match. ggchord takes that report and draws it in R. As you read this introduction, keep an eye on the two coloured stretches. Their positions will let you recognise them even when the picture changes shape.

## How two strips of paper became a plotting system {#history}

The first version, 0.0.1, drew matches between a pair of sequences. Bend the strips into arcs and stretch the ribbon across the open space between them. This is the **chord diagram** that gave ggchord its name. With only A and B on the page, each ribbon has an obvious destination. Version 0.0.2 could put a third sequence on the page. Now a ribbon starting on A might end on B or C, so the comparison needs to say which one.

Adding genes posed a different problem. A gene occupies a stretch on just one sequence. Its name can still be useful even when that stretch has no match on another sequence. By 0.1.0, the sequence lengths, the matches and the genes could come from separate tables. That early choice still pays off. If someone identifies a new gene on A tomorrow, you can add the gene to the picture using its own row.

Another turning point came in 0.9.0. Following ggplot2's approach, each **layer** could have its own data and choose how to draw them. Think of laying a clear sheet over the paper strips. Put genes on one sheet and ribbons on another. Lift the ribbon sheet and the genes are still in the right places. This also lets two people use the same records for different figures.

## What goes on the ruler? {#addresses}

Suppose A is 100 base pairs (bp) long and B is 80. A base pair is one step on either ruler. Open a data file and read **one row** before looking at its column names. Each of these three rows tells you something different.

| What the row says | What you can draw |
| --- | --- |
| Sequence A is 100 bp long. | A ruler from 1 to 100. This sequence is the **reference** for anything measured on A. |
| A feature on A extends from 24 to 29. | A mark covering those six positions on A. A **feature** is something recorded at a location, such as a gene. |
| A from 20 to 40 matches B from 30 to 50. | A ribbon with one end on each ruler. Each end needs a sequence name and two positions. |

The endpoints count too. On A, 20, 21, all the way to 40 make 21 positions. On B the matching stretch also covers 21 positions, a larger share of its shorter ruler. The feature at 24–29 falls inside the match on A. The match alone tells us nothing about whether anyone has recorded a gene on B.

## Follow the same ribbon through four views {#ideas}

{{preview:guide-four-views}}

Start with the arcs. Find A's 20–40 and trace either edge of the ribbon over to B. Now find the ribbon in the parallel rows. Here you can see at a glance how far each stretch lies from the beginning of its sequence. The radial view sets a ruler on each spoke. The two-column view gives the sequence used to ask the comparison question (the **query**) one side and its partner (the **subject**) the other. The figure opens a guide to all four views.

Which arrangement would you show to a colleague who asks whether several genes appear in the same order? Imagine adding three gene arrows to each parallel row. Your colleague can read the two rows from left to right. Someone tracing links among many sequences may find arcs easier to follow. Choosing a **coordinate system** is how you make this decision in ggchord. The four endpoints in the file stay put.

## Read your first four plotting lines {#origins}

Here are the paper strips in R. In the first table, `seq_id` names each reference and `length` gives its full length. In the match table, `start` is the first position on the query (A), and `start2` is the first position on the subject (B). The suffix `2` always identifies the second endpoint.

```{.r}
library(ggchord)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 40,
                  seq_id2 = "B", start2 = 30, end2 = 50)

ggchord(seqs) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit) +
  coord_collinear()
```

Read the last four lines aloud. Take these two references. Draw their rulers as arrows. Draw one ribbon from the row in the match table. Lay the rulers out in parallel. To try the arcs from the first picture, change only the last line to `coord_chord()`. If the reported match actually ends at 42 on A, the edit belongs in the match table instead.

Colour is a separate choice. Suppose each match has a reported percentage of identical letters and you want darker ribbons to mean a higher percentage. A **mapping** in `aes()` tells ggchord which column to read. A **scale** assigns the colours, and the legend tells your colleague how to read them. You can see a [worked example with feature colours](layer-grammar.md#scales) when you need one.

## How the questions grew beyond a ribbon {#detail}

**What is on one molecule?** With a circular molecule, the last numbered base meets the first. A feature can run right across that join. The circular maps in 0.13.1 let readers follow such features around a single ring. In 0.14.0, straight, parallel rulers gave readers a way to compare the order of genes on several sequences. Version 0.15.0 added quantitative tracks. A row of measurements alongside a ruler can show where a value rises or falls.

**Where does a match change direction?** A sequence alignment dot plot puts A on one axis and B on the other. A pair of positions now has a place of its own, just like the row and column of a square on graph paper. A match appears as a segment. Watch which way it slopes as you move along the query axis. This gives you another way to see the direction of a match.

**Which letters are actually there?** Knowing the endpoints of our ribbon will never tell you the letter at A's position 23. Reading it takes the sequence itself. Reading two sequences together, column by column, also takes an alignment showing where gaps fall. By the 0.27.1 release, Fusion could connect an overview and a detail by a source interval. The 0.28 series added character windows you could magnify. In the [six-panel example](case-fusion.md), follow a ribbon in the four parallel rows to a pair of neighbourhoods, then follow one gene to a panel showing 60 bases. You can trace each letter back to its place on the original ruler.

This handbook follows the **v0.50.0-beta.2** API. Version 0.29.0 was the last GitHub release with the earlier API. If you are reading an older analysis, the [version guide](migration.md) will help you find its documentation. The [release notes](../../NEWS.md) give the full history.

## Where to pick up the story {#questions}

To try ggchord for the first time, [draw and save the two-sequence figure](installation.md#layers). If you have your own file open already, [identify what one row describes](formats.md). Then follow the question you came with.

| Your question | Where to start |
| --- | --- |
| Do two genomes carry corresponding genes in the same order? | [Compare genes on parallel rulers](collinear.md). |
| Where are the features and cut sites on one molecule? | [Follow a circular map](circular.md) from its origin around the ring. |
| Which stretches match, and in which direction? | [Read a dot plot](dotplot.md) against its query and subject axes. |
| How can a reader find the piece enlarged in an inset? | [Connect an overview and a detail](fusion.md) by their source coordinates. |
