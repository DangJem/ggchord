Every plotting library reflects a point of view about where bugs come from. In genomic visualization, the nastiest errors are rarely crashes — they are **quiet distortions**: a flipped contig whose axis numbers silently invert, a minus-strand gene encoded backwards, a hidden label that accidentally drops the gene body, or a figure that looks fine on a laptop monitor and collapses into overlapping text when exported to PDF.

`ggchord` is built around **four concrete scientific contracts** designed to prevent those silent failures before a figure ever reaches a manuscript.

<figure class="concept-diagram">
![Biological coordinate precision paired with independent tables and physical millimetre layout](../assets/diagrams/diagram-honest-coordinates.png)
<figcaption>Left: residues (1..L), interbase cuts (0..L), ascending strand intervals, and display flips keep biological addresses intact. Right: independent tidy tables map explicitly into scoped layers solved in real millimetres.</figcaption>
</figure>

## Source coordinates are immutable scientific facts {#real-coordinates}

Rearranging a figure is a visual choice, never an edit to the underlying molecule. In `ggchord`, four coordinate rules hold everywhere:

- **Residues live on `1..L`; interbase cuts live on `0..L`.** A 5,420 bp plasmid owns nucleotide indices `1..5420`. Restriction cleavage, however, breaks the phosphodiester bond *between* bases, so cut sites live on the `0..L` interbase grid (boundary `2` sits strictly between bases `2` and `3`), allowing staggered overhangs such as EcoRI (`2 | 6`) to be represented without pretending a cut is a base.
- **Intervals always stay ascending (`start <= end`).** A gene on the reverse strand never reverses its numbers into `start > end`; biological direction lives in its own `strand` column (`"+"`, `"-"`, or `"."`).
- **Display transformations never rewrite addresses.** Flipping a sequence right-to-left (`orientation = -1`), restricting view to a window, or wrapping a wide alignment into blocks only changes how the ruler is projected onto the page. Base `20–40` remains `20–40`.
- **Repeated views share one source identity.** Placing sequence A on both the left and right banks of a Sankey plot — or in an A–B–A collinear comparison — creates two *display instances* pointing back to one biological reference, never two duplicated genomes.

## Independent tables feed independent layers {#layer-independence}

Many genomics plotting utilities ask you to merge sequences, features, alignments, and quantitative signals into a single wide table before plotting. The moment a dataset has two alignment sets, an unannotated contig, or a second track of measurements, that mega-table becomes brittle.

`ggchord` keeps each observation type in its own plain data frame: one table for reference lengths, separate tables for features, links, sites, or quantitative tracks. Every `geom_*()` layer reads only the table it needs and holds its own internal identity (`id`). You can overlay two competing gene predictions, draw ribbons for adjacent and distant hits in separate layers, or bind text labels to a curated 10-gene subset while all 80 gene bodies remain untouched on the backbone.

## Explicit mappings and scoped scales beat silent guessing {#explicit-mapping}

Bioinformatics files are full of ambiguous column names — a single table routinely contains both genomic and alignment coordinates (`start`, `qstart`, `sstart`, `pos`). Tools that quietly guess columns by name work until the day they plot the wrong interval without warning.

`ggchord` follows modern `ggplot2` discipline: every layer declares its structural and visual roles explicitly via `aes()`. Your original column headers stay untouched, and any missing required role stops immediately with an informative message. Just as importantly, `scale_for()` scopes fill, colour, and track Y-axes to specific named layers or tracks, so gene strands, ribbon percent-identity gradients, and quantitative GC% bands never fight over one shared legend.

## Base pairs along the sequence; millimetres perpendicular to it {#physical-honesty}

A genomic figure lives simultaneously in two unit systems: **biological units** (`bp` or `aa`) running along the sequence axis, and **physical print units** (`mm`) running perpendicular to it for arrow thickness, lane spacing, track height, and label clearance.

Mixing those two worlds is why scaling a plot down for publication breaks hand-tuned offsets. `ggchord` solves perpendicular spacing in millimetres at the actual target export size, sharing one layout engine across previewing, measuring, coordinate queries, and `ggsave()`. When concentric rings or stacked tracks run out of physical radius, `ggchord` reports the exact millimetre deficit rather than silently crushing layers on top of each other — and plotting never secretly runs BLAST, translates codons, or invents missing strands behind your back.

| Common plotting trap | How ggchord prevents it |
| --- | --- |
| Flipping a contig reverses its coordinate ticks | `orientation = -1` reverses only visual layout; ticks still trace true `1..L`. |
| Encoding minus strand via `start > end` | Intervals stay ascending (`start <= end`); direction lives strictly in `strand`. |
| Dropping crowded labels also hides the gene arrow | Feature shapes and labels live in separate layers linked by `feature_id`. |
| Two tracks with different Y ranges look identical | Physical track height (`mm`) is decoupled from data Y limits via `scale_for()`. |
| Exporting to journal width causes label collisions | Preview, diagnostics, and `ggsave()` evaluate one shared physical layout engine. |

Next, explore the [eight coordinate views and visual vocabulary](visual-vocabulary.md) to match your biological question to the right geometry.
