Multi-sequence dot-plot matrices become far easier to scan once sequences are grouped by clade along both axes, fine-scale k-mer repeats sit beneath filtered HSP segments, and marginal quantitative profiles (such as GC content) align alongside the matrix.

## Group both axes and overlay k-mers with HSPs {#grouped-matrix}

Pass `x_group_by = seq_groups(...)` and `y_group_by = seq_groups(...)` into `layout_dotplot()` to widen gutters (`x_group_gap`, `y_group_gap`) between clades, then bracket each side with `geom_seq_group_label(bracket = TRUE)`. Layering `geom_dotplot_point()` (17-mer exact matches) beneath `geom_dotplot_segment()` (BLASTN HSPs coloured by identity) contrasts scattered short repeats against contiguous syntenic blocks.

{{example:dotplot-marginal-tracks}}

## Attach marginal tracks beside a dot plot with `ggchord_fusion()` {#marginal-tracks}

By design, `coord_dotplot()` is a two-axis comparison canvas that accepts `geom_dotplot_point()` and `geom_dotplot_segment()` (as well as `geom_link_line()` and `geom_link_ribbon()`) directly. Whenever you want a marginal quantitative track (GC%, gene density, or coverage) stacked cleanly above or beside a dot plot, compose a slim `coord_collinear()` track panel together with your `coord_dotplot()` panel using **`ggchord_fusion()`** and **`layout_fusion_grid()`**:

{{example:dotplot-fusion-marginal}}

Because both panels read the exact same `pUC19` reference table, GC peaks in the top collinear strip line up directly above the matching coordinates of the self-dotplot below.

## Tuning k-mer length `k` and strand mode {#kmer-tuning}

| Word length `k` | Typical use | Visual trade-off |
| --- | --- | --- |
| `11`–`13` | Divergent loci or small plasmids (< 10 kb) | High sensitivity; denser chance dots |
| `15`–`19` | Related phages, plasmids, organelles | Crisp diagonals with light background |
| `21`–`31` | Large genomes or strict core synteny | Minimal noise; fastest matching |

Set `strand = "both"` in `find_kmer_matches()` whenever you want inverted repeats to appear as falling diagonals alongside forward diagonals.

> **Related topics in Data and operations:** [Coordinates, instances and identity](coordinates-identity.md) and [Sequence search, translation and statistics](sequence-biology.md).

Continue to the complete four-sequence matrix worked study in the [four-sequence alignment dot-plot flagship](case-dotplot.md).
