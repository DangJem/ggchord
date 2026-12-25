A dot plot places the query sequence along the horizontal axis and the subject sequence along the vertical axis. Every point `(x, y)` marks a matching coordinate pair, while a reported local alignment (HSP) connects its start pair to its end pair as a diagonal segment whose slope immediately reveals relative orientation.

## Read a single segment from four coordinates {#draw}

Start with one minimal HSP linking sequence `A` (`20–40 bp`) to sequence `B` (`30–50 bp`). When both strands are positive (`"+"`) and both axes increase left-to-right and bottom-to-top, the segment rises steadily from `(20, 30)` to `(40, 50)` at a crisp `45°` slope under the default `coord_dotplot(ratio = 1)`.

{{example:first-dotplot}}

Notice a core data-contract rule that protects every downstream plot in `ggchord`: endpoints remain stored in ascending one-based closed integer order (`start <= end`, `start2 <= end2`), while relative orientation lives explicitly in `strand` and `strand2` (or `direction`). That separation lets you verify every slope straight against the raw alignment table without ever rewriting coordinates into descending numbers.

## Add forward and reverse-strand alignments {#adapt}

Add two more matches onto the exact same pair of axes: a short `6 bp` forward match (`A 70–75` vs. `B 10–15`) that forms a tiny rising dash near the lower right, and a reverse-strand match (`A 45–56` vs. `B 60–71`, `strand2 = "-"`) that drops cleanly from `(45, 71)` down to `(56, 60)`.

{{example:dotplot-pair}}

Storing `start2 <= end2` even on minus-strand HSPs cleanly separates a **biological inversion** from a **flipped display axis**—a crucial distinction you can inspect visually side by side in [axis direction and ordering](dotplot-axes.md). Always scan both the segment slope and the tick direction printed along each axis before interpreting any downward line as an inversion.

## Compare collinear ribbons against dot-plot signatures {#patterns}

Each column below aligns two synthetic sequences `Q` and `S` built from `20`-position blocks: collinear ribbons sit along the top row, and the exact same intervals projected through `coord_dotplot()` sit underneath. Follow the rust-coloured **B** block across all five structural scenarios to build instant visual intuition.

{{example:dotplot-block-patterns}}

| Structural pattern | Visual signature in `coord_dotplot()` |
| --- | --- |
| Baseline | Blocks A, B, C, and D form one unbroken rising diagonal. |
| Inversion | B flips on S; the ribbon twists and the segment drops from `(21, 40)` to `(40, 21)`. |
| Indel | An insertion X on S pushes C and D upward by `20` positions, opening a clean vertical step. |
| Relocation | B moves after D on S, keeping a rising slope shifted upward to `61–80`. |
| Duplication | One copy of B on Q matches two copies on S, creating two parallel segments above `21–40`. |

Notice why structural biologists love keeping both views inside one grammar: ribbons excel at showing gene order and wide sequence blocks across three or more genomes, whereas dot plots never tangle even when dozens of duplications, transpositions, and inversions cross inside the exact same pair of sequences.

## Plot exact k-mer word matches before aligning {#words}

Before invoking a gapped aligner, scanning exact k-mer word hits with `find_kmer_matches()` and drawing them via `geom_dotplot_point()` immediately reveals conserved diagonals, repeats, and divergent gaps. Below, exact `5`-letter forward matches between two bundled *Opuntia* chloroplast sequences (`AF191659.1` and `AF191658.1`, degapped from the [Biopython teaching alignment](https://github.com/biopython/biopython/blob/master/Doc/examples/opuntia.aln)) form a razor-sharp main diagonal surrounded by scattered random word noise, echoing classical tools such as [Dotter](https://pubmed.ncbi.nlm.nih.gov/8566757/).

{{example:dotplot-word-matches}}

## Understand `ratio`, `expand`, and `clip` defaults {#defaults}

Because `coord_dotplot()` maps source coordinates onto two perpendicular axes, panel proportions directly reshape every perceived angle. Compare three quick calls on the exact same two-segment table: `ratio = 1` enforces true `1 bp : 1 bp` geometry so homologous segments keep exact `45°` angles, `expand = TRUE` adds small padding margins around both ends so endpoint dots do not graze axes, and `ratio = NULL` stretches the comparison to fill whatever box your slide or panel happens to offer—turning `45°` matches into misleadingly steep or flat diagonals.

{{example:dotplot-ratio-expand}}

## What belongs on `coord_dotplot()` versus other layers {#layer-scope}

A dot plot is intentionally specialized as a two-axis coordinate plane. Use **`geom_dotplot_point()`** for exact single-base pairs `(pos, pos2)` such as k-mer seeds, and **`geom_dotplot_segment()`** for interval alignments `(start..end, start2..end2)` such as BLAST HSPs or PAF blocks. Standard ggplot2 overlays like `geom_point()` or `geom_tile()` can also sit directly on the projected plane for binned density summaries (just as the flagship matrix uses `geom_point()` for 1 kb k-mer density bins). Do **not** pass `geom_link_line()` or `geom_link_ribbon()` onto `coord_dotplot()`—those two geoms belong to chord, collinear, spokes, sankey, circular, and grid links; whenever you want marginal sequence tracks alongside a dot plot, compose them cleanly with `ggchord_fusion()`.

## Quick reading checklist before interpreting any dot plot {#checklist}

1. **Verify both axis ranges and tick directions:** Check whether coordinates run `1 → L` left-to-right and bottom-to-top before calling any downward segment an inversion.
2. **Check `ratio`:** Unless you explicitly need to inspect a wildly unequal pair (`100 kb` vs. `2 kb`), prefer `ratio = 1` so identical spans draw at `45°`.
3. **Separate points from segments:** Isolated `geom_dotplot_point()` hits show exact word seeds; continuous `geom_dotplot_segment()` strokes represent gapped local alignments with identity scores.
4. **Inspect blank space carefully:** An empty rectangle may reflect zero homology, aggressive filtering, or simply an uncomputed `(seq_id, seq_id2)` pair absent from your link table.
5. **Notice sequence breaks:** Offsets along either axis signal indels, duplications, or inter-sequence gaps introduced by `x_gap` and `y_gap` in source units.

## Troubleshooting first dot plots {#dotplot-troubleshoot}

- **Nothing draws inside the panel:** Confirm every `seq_id` and `seq_id2` in your link table matches `seq_id` inside the primary `ggchord()` sequence table verbatim (including version suffixes such as `.1`).
- **All matches bunch tightly along one edge:** Check whether one sequence length is `10×` longer than its partner while `ratio = 1`—either zoom with `xlim`/`ylim` or compare `ratio = NULL` alongside a note stating unequal axis scales.
- **Slopes look reversed unexpectedly:** Inspect `strand`, `strand2`, and `layout_dotplot()` orientation flags together; never edit coordinates into descending order to fix an upside-down plot.
- **Segment endpoints touch axis borders awkwardly:** Set `expand = TRUE` on `coord_dotplot()` when displaying a few isolated teaching hits.

## Why diagonal slope equals the ratio of subject length to query length {#slope-math}

On a true `ratio = 1` dot plot, an ungapped alignment spanning exactly `100` query bases and `100` subject bases always climbs at `45°` (slope `+1`) or drops at `-45°` (slope `-1`). Whenever a segment tilts noticeably steeper or shallower than `45°` under `ratio = 1`, that angle directly signals either net insertions/deletions inside the gapped alignment or a shifted coordinate system such as comparing nucleotide bases (`bp`) on one axis against amino acid residues (`aa`, `3 bp` per codon) on the other. Always inspect the numeric ticks alongside the slope before assuming visual distortion.

## Distinguishing gaps inside a diagonal from genuine breakpoints {#gap-vs-break}

Two broken segments lying on the *exact same collinear line* separated by a small horizontal or vertical jump represent a **local indel or divergent patch** inside one conserved block. By contrast, when the second segment shifts sharply *off* that diagonal line into a completely different vertical row, or reverses slope from rising to falling, you are witnessing a **structural relocation or inversion breakpoint**. Training your eye to trace the invisible `45°` ruler across blank space makes reading bacterial rearrangements effortless.

## Keeping `location_type` and `location_type2` consistent in `geom_dotplot_*()` {#dotplot-loc-type}

Both `geom_dotplot_point()` and `geom_dotplot_segment()` expose `location_type` and `location_type2` so mixed workflows can state explicitly whether coordinates represent inclusive base cells (`1..L`) or inter-base boundaries (`0..L`). For routine BLAST, PAF, and `find_kmer_matches()` outputs, leaving the default `NULL` interprets integer coordinates natively as standard one-based closed positions—matching textbook biological conventions cleanly without manual `-1` adjustments.

## Pairing dot plots cleanly with manuscript captions {#dotplot-caption}

A reproducible dot-plot caption answers five concise questions in two sentences: which sequences sit on the horizontal query axis and vertical subject axis (with lengths), whether matches are exact `k`-mer words or gapped local alignments, which strand mode or filter cutoffs were applied, whether `ratio = 1` was preserved, and what colour and linewidth encode. Writing those five facts explicitly lets any reader reproduce and verify your figure without digging through supplementary code.
