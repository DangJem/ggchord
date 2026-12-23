Imagine laying two numbered paper strips side by side on a desk. Label them **A** (100 units) and **B** (80 units). Highlight positions 20–40 on A and 30–50 on B, then connect the two highlights with a translucent ribbon. Anyone looking at your desk can trace the relationship between those two stretches without reading a raw alignment table. That physical picture is the core idea behind **ggchord**.

In genomics, each numbered box is a base pair (bp) or amino acid (aa), and each strip is a reference sequence with a known total length. `ggchord` brings that ruler-and-layer model into R and `ggplot2` so you can explore genomes, genes, alignments, quantitative signals, and single-residue characters within one coherent grammar.

## Design philosophy {#philosophy}

Before writing any code, four simple principles explain almost every design choice in `ggchord`:

- **Real source coordinates stay intact.** A sequence of length 100 always spans positions 1 to 100. Reversing a display row, cropping a viewing window, wrapping an alignment across lines, or zooming into a detail panel never alters or invents biological coordinates.
- **Data tables and layers stay independent.** Sequence lengths, genes, pairwise matches, restriction cuts, and coverage tracks live in separate ordinary data frames. Each layer reads its own table, so adding or hiding a layer never disturbs the others.
- **Mappings are explicit.** You tell each layer which column holds the sequence identifier, start, end, or colour using `aes()`. `ggchord` never guesses meaning from column headers, so your original column names stay free.
- **Geometry defines shapes; coordinates define projections.** The same ribbon or gene arrow can be projected onto arcs, parallel rows, spokes, two columns, concentric rings, a two-axis dot plot, or an aligned character grid simply by switching the `coord_*()` line.

## How ggchord evolved {#history}

| Milestone | What was added | Problem it solved |
| --- | --- | --- |
| **v0.0.1 – v0.1.0** | Multi-sequence chord ribbons and separate gene tables | Show pairwise interval matches and independent gene annotations around a circle. |
| **v0.9.0** | `ggplot2`-style independent layers | Let users compose arbitrary combinations of sequences, features, and links freely. |
| **v0.13 – v0.15** | Single-sequence circular maps, collinear rows, and quantitative tracks | Support plasmid annotation, linear synteny, and numeric signals along backbones. |
| **v0.18 – v0.28** | Spokes, dot plots, multi-panel Fusion, and residue/alignment grids | Bridge macro genome overviews down to individual aligned bases and gaps. |
| **v0.50.0 (current)** | Explicit `aes()` mapping, unified layered engine, multi-ring circles, paired strands, and sequence groups | Eliminate implicit column guessing, unify all seven coordinates, and make complex layouts physically predictable. |

## Four lines to read the grammar {#origins}

You do not need to memorize many functions to read a `ggchord` plot. Every figure follows the same four-part recipe: **references + mapping**, **backbone**, **observations**, and **coordinate system**.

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

Read those last four lines aloud in plain English:

1. `ggchord(seqs, aes(...))` registers the two reference rulers and declares which columns hold their names and lengths.
2. `geom_seq_arrow()` draws both backbones as directional arrows.
3. `geom_link_ribbon(...)` draws one ribbon connecting 20–40 on A to 30–50 on B.
4. `coord_collinear()` lays the rulers out on parallel rows — replace only this last line with `coord_chord()` to bend the exact same data into arcs.

{{preview:guide-four-views}}

## Choosing your view and where to start {#questions}

Ready to build your first figure? Start with [installation and your first plot](installation.md#layers), or jump directly to the coordinate chapter that matches your scientific question:

| Your question | Coordinate system | Guide chapter |
| --- | --- | --- |
| Global interval links among several sequences | `coord_chord()` | [Chord diagrams](chord.md) |
| Gene order, inversions, and paired strands on rows | `coord_collinear()` | [Collinear synteny](collinear.md) |
| Relationships radiating from one sequence to partners | `coord_spokes()` | [Spokes plots](radial-synteny.md) |
| Directed query-to-subject flow in two columns | `coord_sankey()` | [Sankey two-column plots](sankey.md) |
| Plasmids, restriction cuts, or concentric multi-ring genomes | `coord_circular()` | [Circular maps](circular.md) |
| Local alignment slopes and exact k-mer dot matrices | `coord_dotplot()` | [Alignment dot plots](dotplot.md) |
| Multiple sequence alignments, gaps, consensus, and logos | `coord_grid()` | [Character and alignment grids](grid-guide.md) |
| Linking genome overviews to magnified residue details | `ggchord_fusion()` | [Fusion multi-view composition](fusion.md) |

Already have genomics files (FASTA, GFF3, GenBank, BLAST, PAF, BED, VCF) ready to load? Visit [Data and operations](formats.md) at any time.

<span id="addresses"></span><span id="ideas"></span><span id="detail"></span>
