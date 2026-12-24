Choosing the right coordinate system does more for figure clarity than any colour palette ever will. Because every view in `ggchord` reads the exact same canonical sequence, feature, link, and signal tables, switching perspectives costs only a single line of code — the real skill is knowing **which geometry makes your biological pattern effortless to read**.

<figure class="concept-diagram">
![Visual blueprint of ggchord's seven coordinate systems and Fusion multi-panel composition](../assets/diagrams/diagram-coordinate-atlas.png)
<figcaption>All seven coordinate systems plus Fusion share one data and layer grammar, organized here into multi-sequence comparisons, circular architectures, two-axis and residue views, and cross-scale composition.</figcaption>
</figure>

## Pick a view by the biological question {#views}

### Comparing multiple genomes or gene clusters {#multi-sequence}

- **Chord (`coord_chord()`)** bends sequences into arcs around a single circle. Use it when you want a compact global map of all-versus-all homologous blocks across 2–10 genomes, especially paired with clade gaps (`seq_groups()`) or dense-hit bundling (`stat_link_bundle()`).
- **Collinear (`coord_collinear()`)** lays sequences along parallel horizontal rows or vertical columns. Reach for it whenever **gene order, inversions, distance scaling, or landmark alignment** (`coord_collinear(anchor = ...)`) is the core story — or when you need antiparallel double-stranded DNA duplex views (`layout_pair()`).
- **Spokes (`coord_spokes()`)** radiates straight rulers outward from a central hub. It keeps straight-line ruler readability while opening generous angular wedges between sequences, shining when one focal genome connects to several partner lineages.
- **Sankey (`coord_sankey()`)** mirrors every sequence onto a query bank (left or top) and a subject bank (right or bottom). Choose it when **query → subject directionality** and clean proportional ribbon widths matter more than circular compactness.

### Mapping circular molecules and concentric lineages {#circular}

- **Single-ring Circular (`coord_circular()`)** closes one plasmid, phage, or organelle genome onto a 360° backbone with native wrap-around across the origin, directional primers, interbase restriction cuts, quantitative rings, and repelled elbow label callouts.
- **Multi-ring Circular (`coord_circular(rings = "groups")`)** places related circular molecules on **concentric rings** (`layout_ring()`), aligning conserved cassettes radially across clean inter-ring corridors with zero-crossing beams and per-ring quantitative tracks.

### Diagnosing repeats, mutations, and multi-scale structure {#dotplot}

- **Dotplot (`coord_dotplot()`)** plots query positions along X and subject positions along Y. Forward synteny traces rising diagonals, inversions trace falling diagonals, duplications appear as parallel shifted diagonals, and `geom_dotplot_point()` surfaces fine-scale k-mer repeat clouds.
- **Sequence Grid (`coord_grid()`)** renders individual nucleotides or amino acids in wrapped character matrices with honest alignment gaps (`pos = NA`), reference dot-diff highlighting (`reference = ...`), consensus strips, Shannon-bits or probability sequence logos, restriction cuts, and intramolecular pairing arcs.
- **Fusion (`ggchord_fusion()`)** combines any number of independent `ggchord` plots on one grid or custom canvas (`layout_fusion()`) and connects matching intervals across panels with true biological bridges — letting a single figure walk readers from a four-genome overview down to 60 base pairs.

## Six visual marks you will see everywhere {#marks}

Across all eight views, biological evidence maps to six consistent mark primitives:

| Visual mark | What it encodes | Reading cue |
| --- | --- | --- |
| **Sequence backbone** | One reference molecule spanning its full true length (`1..L`). | Backbone arrowheads mark *display path direction*, distinct from individual gene strands. |
| **Feature intervals & arrows** | Coding sequences, promoters, domains, primers, or highlighted spans. | Arrowheads always denote *biological strand* (`+` vs. `-`), even on a reversed backbone. |
| **Sites & interbase cuts** | Single residues (`pos`, `1..L`) or cleavage boundaries (`0..L`). | Staggered enzymes can mark distinct top- and bottom-strand boundaries between bases. |
| **Ribbons & point links** | Interval alignments (HSPs, synteny blocks) or point pairs. | Each ribbon end spans the true interval width on its own sequence ruler. |
| **Quantitative tracks** | Measured values along a sequence (GC%, read depth, occupancy, heat tiles). | Read magnitudes against the track's Y axis; band thickness (`mm`) sets print space only. |
| **Residue cells, consensus & logos** | Individual letters across discrete alignment columns. | Gaps (`-`) occupy an alignment column without owning a source residue coordinate (`pos = NA`). |

## Where to go next {#next-steps}

Read [Evolution & architecture history](ggchord-history.md) to see how these eight views unified into the `v0.50.0` layered engine, explore the story behind the [`ggchord` emblem](logo-story.md), or jump straight into hands-on code in [Get started](installation.md).
