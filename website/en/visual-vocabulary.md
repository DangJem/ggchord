Before writing R code, it helps to build a **visual vocabulary** — knowing what each graphical mark represents scientifically and which coordinate view answers which biological question. Once you can read a figure effortlessly, writing the code to build it becomes straightforward.

## Six visual marks you will meet everywhere {#marks}

Across nearly all `ggchord` figures, data appear through six consistent mark types:

| Visual mark | Biological meaning | Key reading habit |
| --- | --- | --- |
| **Sequence backbone** | A reference molecule with its complete source length (`1..L`). | Check the tick ruler and backbone arrowhead to see scale and display direction before reading any feature. |
| **Interval features & gene arrows** | Coding sequences, promoters, domains, primers, or highlighted regions (`start..end`). | An arrow tip shows **biological strand** (`+` vs. `-`), which is independent of whether the backbone was reversed for display. |
| **Sites & interbase cuts** | Single-residue positions (`pos`) or restriction cleavage boundaries (`0..L`). | Cuts sit *between* bases; staggered enzymes can mark top and bottom strands at distinct boundaries. |
| **Ribbons & point links** | Observed interval alignments (HSPs, synteny blocks) or point-to-point matches. | Ribbon width at each end matches real interval length on that sequence; crossing ribbons indicate inversions or rearrangements. |
| **Quantitative tracks** | Measured numbers along a sequence (GC%, read depth, coverage, occupancy). | Read height against the track's numerical Y axis; band thickness in millimetres controls visual space, not data magnitude. |
| **Character cells, consensus & logos** | Individual DNA, RNA, or amino-acid letters across aligned columns. | A gap (`-`) occupies an alignment column without owning a source residue position (`pos = NA`). |

## Choosing among the seven coordinates and Fusion {#views}

Every coordinate system projects your biological records onto a different geometry to highlight a different question:

### 1. Comparing relationships among multiple sequences {#multi-sequence}

- **Chord (`coord_chord()`):** Places all references as arcs around one shared circle. Ideal for global overviews of pairwise matches across 2–10 sequences where you want to spot dominant homologous blocks at a glance.
- **Collinear (`coord_collinear()`):** Places sequences on parallel straight rows (or vertical columns). Best for reading gene order, synteny conservation, inversions, shared coordinate axes, and **double-stranded paired DNA views** (`layout_pair()`).
- **Spokes (`coord_spokes()`):** Projects sequences as straight rulers radiating outward from a central hub. Combines straight-ruler readability with wide open corridors between spokes — great when one focal sequence connects to several partners.
- **Sankey (`coord_sankey()`):** Mirrors sequences onto a query bank (left) and a subject bank (right). Best when directionality (query → subject) and proportional ribbon widths matter most.

### 2. Inspecting circular molecules and concentric rings {#circular}

- **Single-ring Circular (`coord_circular()`):** Closes one circular molecule (such as an expression plasmid or organelle genome) around a full 360° ring, with native support for features crossing the origin, primers, enzyme cuts, quantitative rings, and crowded exterior label callouts.
- **Multi-ring Circular (`coord_circular(rings = "groups")`):** Arranges grouped or multiple genomes onto **concentric rings** with per-ring quantitative tracks and cross-ring homology ribbons cleanly routed across the inter-ring corridor.

### 3. Diagnosing pairwise alignment structure and repeats {#dotplot}

- **Dotplot (`coord_dotplot()`):** Plots query positions horizontally and subject positions vertically. Rising diagonals indicate collinear forward matches, falling diagonals reveal inversions, parallel shifted diagonals reveal duplications or translocations, and word-match clouds expose fine-scale repeats.

### 4. Reading base-level alignments and bridging scales {#grid-fusion}

- **Sequence Grid (`coord_grid()`):** Displays discrete character matrices wrapped cleanly into blocks, combining per-letter colouring, gap handling, consensus rows, sequence logos (bits/probability/count), column tracks, interbase cuts, and intramolecular pairing arcs.
- **Fusion (`ggchord_fusion()`):** Not a single coordinate system, but a **multi-panel composition engine**. Place any combination of independent `ggchord` plots side by side and connect matching regions across panels — for example, tracing a conserved block from a four-genome overview into a collinear gene window and finally down to 60 individual nucleotides.

## Where to go next {#next-steps}

| Your goal right now | Recommended destination |
| --- | --- |
| Discover the story behind the brand-new `ggchord` emblem | [The ggchord logo: Where Sequences Converge](logo-story.md) |
| Install `ggchord` and save your first figure in 5 minutes | [Get started](installation.md) |
| Learn one coordinate system step by step like a textbook | [Plotting guide](chord.md) (8 dedicated chapters) |
| Import FASTA/GFF3/GenBank/BLAST/PAF/BED/VCF files or master tracks, shapes & scales | [Data and operations](formats.md) |
| Look up exact function signatures, defaults, and error contracts | [API reference](reference.md) |
