Once you can read a single pairwise dot plot and a four-sequence matrix, the next step is structuring multi-sequence comparisons cleanly along both axes. `layout_dotplot()` controls ordering, display orientation, inter-sequence spacing, and clade grouping independently for the X (query) and Y (subject) axes.

## Group sequences along both axes and compare k-mers with HSPs {#grouped-matrix}

Passing `x_group_by = seq_groups(...)` and `y_group_by = seq_groups(...)` to `layout_dotplot()` inserts wider visual gutters (`x_group_gap`, `y_group_gap`) between clades while keeping tight gaps (`x_gap`, `y_gap`) inside each clade. Adding **`geom_seq_group_label(axis = "x", side = "top", bracket = TRUE)`** and **`geom_seq_group_label(axis = "y", side = "right", bracket = TRUE)`** prints clean clade brackets around the perimeter of the matrix.

Combining two complementary evidence layers inside the same matrix reveals both fine-scale sequence conservation and filtered macro-syntenic structure:

- **`find_kmer_matches(..., k = 17, strand = "both")`** paired with **`geom_dotplot_point()`** surfaces every exact 17-mer forward and reverse-complement match as a crisp background point cloud.
- **`geom_dotplot_segment()`** overlays BLASTN HSP intervals coloured by sequence identity (`scale_colour_identity_pct()`), distinguishing contiguous homologous blocks from scattered short repeats.

{{example:dotplot-marginal-tracks}}

## Tuning k-mer length `k` and strand mode {#kmer-tuning}

Choosing `k` balances sensitivity against background noise:

| Word size `k` | Best used for | Visual effect |
| --- | --- | --- |
| `11`–`13` | Divergent genomes or short plasmids (<10 kb) | High sensitivity; denser random background speckles |
| `15`–`19` | Closely related phages, organelles, or plasmids | Crisp diagonals with minimal background noise |
| `21`–`31` | Large chromosomes or high-identity synteny checks | Ultra-clean exact cores; fast computation |

Always set `strand = "both"` when you want inversions to appear as falling diagonals alongside rising forward diagonals.

> **Data and operations deep dive:** See how source coordinates map into multi-panel dot plots in [Coordinates, instances and identity](coordinates-identity.md), and inspect sequence statistics and motif finders in [Sequence search, translation and statistics](sequence-biology.md).
