Imagine laying two numbered paper strips side by side on a desk. Label them **A** (100 units long) and **B** (80 units long). Highlight positions 20–40 on A and 30–50 on B, then connect the two highlights with a translucent ribbon. Anyone looking at your desk can trace the relationship between those two stretches immediately without reading a raw alignment table. That physical picture is the core idea behind **ggchord**.

In genomics, each numbered unit is a base pair (bp) or amino acid (aa), and each strip is a reference sequence with a known total length. **ggchord** brings that ruler-and-layer model into R and `ggplot2`, allowing you to visualize genomes, gene annotations, pairwise alignments, quantitative signals, and individual residue alignments within one consistent visual grammar.

## What ggchord lets you explore {#philosophy}

Instead of offering a separate incompatible tool for every diagram style, `ggchord` treats all sequence graphics as projections of the same underlying biological facts. Using the exact same reference lengths, feature intervals, and match records, you can:

- **Compare multiple genomes** around a circle (Chord), along parallel rulers (Collinear), radiating from a centre (Spokes), or across directed query-and-subject banks (Sankey).
- **Annotate circular molecules and concentric genomes** with plasmids, primers, staggered restriction cuts, high-density callout labels, and multi-ring comparative tracks.
- **Inspect alignment structure and sequence letters** through two-axis HSP/k-mer dot plots and wrapped multiple-sequence alignment grids with consensus rows and sequence logos.
- **Bridge biological scales** by linking genome-wide overviews directly to magnified gene regions and base-level sequences inside one coordinated Fusion layout.

{{preview:guide-four-views}}

## Four lines to read the basic syntax {#origins}

This introductory section deliberately keeps code to a minimum so you can build intuition first. Still, seeing one tiny complete plot makes the grammar concrete. Every `ggchord` figure follows the same four-part recipe: **references + mapping**, **backbone**, **observations**, and **coordinate system**.

```{.r}
library(ggchord)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit  <- data.frame(seq_id = "A", start = 20, end = 40,
                   seq_id2 = "B", start2 = 30, end2 = 50)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_link_ribbon(aes(seq_id, start, end, seq_id2, start2, end2), data = hit) +
  coord_collinear()
```

Read the last four lines aloud in plain English:

1. `ggchord(seqs, aes(...))` registers the two reference rulers and declares which columns hold their names and total lengths.
2. `geom_seq_arrow()` draws both backbones as directional rulers.
3. `geom_link_ribbon(...)` draws one ribbon linking positions 20–40 on A to 30–50 on B.
4. `coord_collinear()` lays the rulers out on parallel rows — replace only this last line with `coord_chord()` to bend the exact same data into circular arcs.

## Explore this introduction {#history}

If you are brand new to `ggchord`, read the four companion essays in this section in order before diving into hands-on plotting:

| Page | What you will learn |
| --- | --- |
| [Design philosophy & core principles](design-philosophy.md) | Why real source coordinates never change, why tables and layers stay independent, why mappings are explicit, and how physical spacing keeps dense figures honest. |
| [Evolution & architecture history](ggchord-history.md) | How `ggchord` evolved from early multi-sequence chord plots to the unified v0.50.0 seven-coordinate and Fusion architecture. |
| [Eight views & visual vocabulary](visual-vocabulary.md) | How to read every mark (backbones, arrows, ribbons, cuts, tracks, logos) and how to pick the right coordinate system for your question. |
| [The ggchord logo: Where Sequences Converge](logo-story.md) | The story, symbolism, and design behind the *Where Sequences Converge* (`萬序歸弦圖`) emblem. |

## Ready to start plotting? {#questions}

When you are ready to run code in R, head to [Get started](installation.md#layers) to install the package and save your first figure, or visit [Data and operations](formats.md) if you already have FASTA, GFF3, GenBank, BLAST, PAF, BED, or VCF files waiting to be loaded.

<span id="addresses"></span><span id="ideas"></span><span id="detail"></span>
