A single comparative-genomics figure often forces a researcher to stitch together four unrelated programs: a circular-genome script for synteny overview, a desktop plasmid editor for cloning vectors, a dot-plot utility for repeats, and an alignment viewer for conserved residues — followed by hours of manual nudging in vector illustration software whenever the underlying data change.

**ggchord** brings that entire macro-to-micro workflow into R and `ggplot2`. Instead of learning a separate plotting interface for every figure type, you work with **one visual grammar** anchored directly to true biological coordinates (`1..L` for residues and `0..L` for interbase cuts). Change the coordinate system, and the exact same sequence tables re-project cleanly from circular arcs to parallel gene rows, concentric plasmid rings, two-axis dot plots, or wrapped residue alignments.

<figure class="concept-diagram">
![One composable grammar spanning macro genomes, circular plasmids, and single-residue alignments](../assets/diagrams/diagram-multiscale-bridge.png)
<figcaption>From whole-genome synteny down to individual nucleotides or amino acids, ggchord combines independent data layers, seven coordinate projections, and Fusion cross-scale bridges inside one ggplot2 grammar.</figcaption>
</figure>

## Why biologists reach for ggchord {#philosophy}

Most sequence-plotting tools make you choose between convenience and scientific fidelity: either they hide your coordinate rules behind rigid presets, or they make you calculate raw page polygons by hand. `ggchord` sits cleanly between those extremes:

- **One workflow from chromosomes to single bases.** Compare genome-wide homology around a circle (`coord_chord()`) or along parallel tracks (`coord_collinear()`), map high-density plasmids and concentric vector lineages (`coord_circular()`), inspect structural repeats (`coord_dotplot()`), render aligned DNA/protein letters with Shannon sequence logos (`coord_grid()`), and connect panels across scales (`ggchord_fusion()`).
- **Reproducible by construction.** Your sequence lengths, gene annotations, BLAST/PAF matches, and quantitative tracks stay in ordinary R data frames. When a reviewer asks to flip a contig, swap a clade order, or resize a figure for an 85 mm journal column, you change one line of code rather than redrawing the figure by hand.
- **Native `ggplot2` composition.** Visual encoding belongs to `aes()` and `scale_*()`, styling belongs to `theme_*()`, and multiple layers of the same kind coexist freely without overwriting one another.

## Reading the grammar in five lines {#origins}

This introductory section stays light on code so you can absorb the mental model first. Still, seeing one minimal expression shows how closely `ggchord` mirrors standard `ggplot2`:

```r
ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links
  ) +
  coord_chord()
```

Each line answers one distinct question:

1. **`ggchord()`** registers the reference sequences and their true full lengths.
2. **`geom_seq_arrow()`** draws the sequence backbones as scaled rulers.
3. **`geom_gene()`** and **`geom_link_ribbon()`** layer independent biological evidence onto those rulers without forcing you to merge `genes` and `links` into one table.
4. **`coord_chord()`** decides how the rulers sit on the page — swap this final line to `coord_collinear()`, `coord_spokes()`, or `coord_sankey()` to view the exact same evidence in a different geometry.

## How to read this introduction {#history}

If you are encountering `ggchord` for the first time, the next four short chapters build a complete picture before you touch real bioinformatics files:

- **[Design philosophy & core principles](design-philosophy.md)** — The four scientific contracts behind `ggchord`: immutable biological coordinates, independent layers, explicit mappings, and physical millimetre layout.
- **[Eight views & visual vocabulary](visual-vocabulary.md)** — A visual decision guide to the seven coordinate systems and Fusion, plus how to read every graphical mark accurately.
- **[Evolution & architecture history](ggchord-history.md)** — How `ggchord` grew from a circular synteny script into the unified `v0.50.0` layered engine.
- **[The ggchord logo: Where Sequences Converge](logo-story.md)** — The story and visual symbolism behind the *Where Sequences Converge* (`萬序歸弦圖`) emblem.

## Ready to draw? {#questions}

When you want to run code in R right away, jump to [Get started](installation.md#layers) to install the package and save your first figure, or open [Data and operations](formats.md) if you already have FASTA, GFF3, GenBank, BLAST, PAF, BED, or VCF files ready to load.

<span id="addresses"></span><span id="ideas"></span><span id="detail"></span>
