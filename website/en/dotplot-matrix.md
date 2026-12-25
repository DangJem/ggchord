Place sequences `A` and `B` along *both* axes and `coord_dotplot()` builds a `2 × 2` matrix of four distinct cells: `(A, A)`, `(A, B)`, `(B, A)`, and `(B, B)`. Every row inside your link table lands strictly inside the **one ordered `(seq_id, seq_id2)` cell** named by that row—turning multi-sequence dot plots into honest, auditable comparison grids.

## Read one ordered `(seq_id, seq_id2)` cell on full domains {#domains}

Each axis below holds sequence `A` (`100 bp`) followed by `B` (`80 bp`), separated by a `5 bp` display gap (`x_gap = 5`, `y_gap = 5`). Because the single alignment row names query `A` and subject `B`, its segment renders exclusively inside the `(A, B)` cell—never mirrored automatically into `(B, A)`:

{{example:dotplot-observed-pairs}}

Follow the segment straight downward to read its query span on `A`, then straight leftward to read its subject span on `B`. Swapping `seq_id` and `seq_id2` would relocate that same match into the lower-right `(B, A)` cell instead. That strict one-row-one-cell contract guarantees `ggchord` never invents comparison runs you did not actually compute.

## Drop redundant self-comparisons with `drop_self_links = TRUE` {#empty}

In a `4 × 4` phage matrix (`16` cells total), the four bright diagonal self-cells (`A→A`, `B→B`, `C→C`, `D→D`) often steal far more visual attention than the twelve cross-genome comparisons you actually care about! Passing `drop_self_links = TRUE` inside **`filter_ggchord_links()`** empties the main diagonal cleanly while keeping every sequence domain and cell frame intact so readers compare off-diagonal synteny effortlessly:

{{example:dotplot-asymmetric-matrix}}

Notice how honest that comparison is: the blank cells still show alternating white and pale green background boxes proving all four genomes sit on both axes, while the cross-genome synteny diagonals step straight to the foreground. Pair this plot with a brief caption note stating *“self-comparison cells omitted (`drop_self_links = TRUE`)”* so no reader confuses cleared diagonal boxes with broken input files.

## Why `A → B` and `B → A` are not always identical in real BLAST runs {#asymmetry}

Readers coming from exact k-mer dot plots expect cell `(A, B)` and cell `(B, A)` to be exact transposes of one another. Indeed, for symmetric `find_kmer_matches()` word counts, both orders always agree to the exact integer (`53,778` pairs in `case-dotplot.md`!). By contrast, heuristic aligners like BLASTN compute database sizes, seeding, and extension starting from the query—so running `A` against `B` may return `7` HSPs while running `B` against `A` returns `8` HSPs! Preserving both ordered cells explicitly exposes real aligner asymmetry instead of quietly hiding it.

## Interpret blank matrix cells rigorously {#blank-cells}

A blank cell inside a multi-sequence matrix has **three completely distinct explanations**—never jump straight to “zero homology” before auditing your table:

1. **No comparison run supplied:** Your script ran only upper-triangle pairs (`A→B`, `A→C`, `B→C`) and skipped reverse queries.
2. **Filtered out by threshold:** Running `filter_ggchord_links()` with `min_identity_pct = 90` or `min_length = 1500` emptied a cell that originally held weak HSPs.
3. **Genuine sequence divergence:** Both `(seq_id, seq_id2)` ran cleanly at permissive cutoffs (or with short `k`-mers) and returned zero shared matches.

## Audit pair counts with one line of `dplyr` {#audit-counts}

Before exporting any `N × N` comparison matrix for peer review, print `links |> dplyr::count(seq_id, seq_id2)` right beside your script output. Compare the count matrix before and after `filter_ggchord_links()` so every single empty cell traces back to either an intentional filter rule or true absence of homology.

## Designing asymmetric `M × N` rectangular comparison grids {#rectangular-grids}

You never have to compare the same set against itself! For example, put `3` finished chromosome references along `x_order` and `6` draft assembly scaffolds along `y_order` inside `layout_dotplot()`. Only those `3 × 6 = 18` ordered cells render, creating an uncluttered alignment map where one glance verifies which scaffolds belong to which chromosome and whether any scaffold spans a chimeric breakpoint between two columns.

## Controlling cell border readability across matrix sizes {#cell-borders}

On a `2 × 2` or `4 × 4` matrix, alternating pale green and white rectangles plus crisp grey borders separate cells effortlessly even without wide gutters. Once a matrix grows past `8 × 8`, shrink tick text slightly, widen `ggsave()` canvas dimensions (`12 × 12 in` or larger), and check whether grouping related genomes with `x_group_gap` / `y_group_gap` (`3.7.8`) splits the grid into digestible clade blocks.

## Move seamlessly from matrix overview to base-level inspection {#readout}

Use `coord_dotplot()` matrices first to discover *which* pairs share rearrangements, duplications, or inversions and *where* those breakpoints sit. Then zoom a single pair with `xlim`/`ylim` (`3.7.3`), draw ribbon gene tracks via `coord_collinear()` (`3.3`), or step straight down to single-character mismatches with `coord_grid()` (`3.8`).

## Troubleshooting multi-sequence matrix layouts {#matrix-troubleshoot}

- **Extra unwanted blank columns appear on X or Y:** Remember `layout_dotplot(x_order = ..., y_order = ...)` controls which sequences sit on each axis—if omitted, all sequences present in `ggchord()` populate both axes.
- **Expected `(B, A)` cell is missing:** Confirm your input table actually contains rows with `seq_id = "B"` and `seq_id2 = "A"`; `ggchord` never mirrors rows implicitly.
- **Top sequence IDs touch on a `4 × 4` matrix:** Raise `x_gap` and `y_gap` in source units (e.g., `12000–18000` on `50 kb` phages) or export wider.
- **Legend crowds the right edge of a tall rectangular matrix:** Switch to `theme_ggchord_publication()` (which places horizontal guides cleanly below the matrix) or resize `ggsave()` dimensions.

## Planning balanced matrix dimensions from `2 × 2` up to `12 × 12` {#matrix-scaling}

Dot-plot matrices scale quadratically in cell count (`4`, `16`, `36`, `64`, `144`), meaning labels and margins tighten rapidly once you exceed five sequences per axis. Up to **`4 × 4`**, every accession, start/end tick, and fine HSP stays comfortably legible on a standard `8 × 8 in` to `12 × 12 in` journal page. Between **`5 × 5` and `8 × 8`**, increase `x_gap` proportionally, drop redundant internal annotations, and move the identity legend to the bottom with `theme_ggchord_publication()`. Beyond **`10 × 10`**, consider splitting cohorts into clade-focused sub-matrices or switching to an average nucleotide identity (ANI) heatmap for the global summary.

## Checking cell shading consistency when alternating rectangles guide the eye {#matrix-shading}

In a multi-sequence matrix without grid frames, it is surprisingly easy for a reader's eye to slip one row up or down when tracing a distant off-diagonal HSP back to its subject axis. `coord_dotplot()` automatically draws subtle alternating white and pale green background rectangles framed by crisp grey borders so every cell row and column lines up cleanly—without stealing visual contrast from dark `k`-mer clouds or vivid identity segments.

## Upper-triangle vs. full-matrix reporting in comparative genomics {#upper-vs-full}

For exact symmetric metrics such as `find_kmer_matches()` word counts, every cell `(B, A)` carries the exact transpose of `(A, B)`—making either a full matrix or an upper-triangle summary scientifically complete (just note clearly in the caption if lower-triangle runs were omitted). By contrast, whenever displaying heuristic BLASTN or minimap2 alignments where query selection alters hit boundaries and counts, presenting the **full ordered matrix** stays strictly faithful to both directional runs and lets readers verify aligner asymmetry directly.

## Aligning matrix sequence order to phylogenetic clustering {#matrix-phylo-order}

An alphabetically sorted `4 × 4` or `6 × 6` matrix often scatters close sister genomes into opposite corners, breaking high-identity blocks apart into confusing checkerboard fragments. Sorting both `x_order` and `y_order` to match your phylogenetic tree pulls closely related genomes side by side along the main diagonal—turning chaotic squares into clean, nested warm-yellow blocks that communicate evolutionary clades in a single glance.

## Avoiding silent ID mismatches across pairwise alignment tables {#matrix-id-audit}

When merging sixteen separate pairwise BLAST TSV outputs into a single matrix data frame, one file occasionally keeps a FASTA description suffix (`MT108731.1_phage`) while another drops it (`MT108731.1`). Before calling `ggchord()`, always verify `all(unique(c(links$seq_id, links$seq_id2)) %in% seqs$seq_id)`—catching a single stray suffix early avoids mysterious half-empty rows across the matrix.

## Using consistent `x_gap` and `y_gap` values across square matrices {#square-gaps}

Whenever comparing an identical set of sequences along both axes, keep `x_gap` equal to `y_gap` so every self-comparison cell on the main diagonal stays a true square rather than a slightly stretched rectangle. Asymmetric gaps (`x_gap = 2000`, `y_gap = 12000`) shift the diagonal angle visually across the whole page and make visual comparisons between rows and columns subtly harder.

## Auditing duplicate `(seq_id, seq_id2)` rows before drawing {#dup-rows}

Re-running BLAST or concatenating two overlapping TSV exports accidentally stacks duplicate HSP lines directly atop one another—inflating `n` counts silently and making translucent strokes look artificially darker! Calling `dplyr::distinct(seq_id, start, end, seq_id2, start2, end2, strand, strand2, .keep_all = TRUE)` once during preparation protects every matrix summary from silent double-counting.

## Exporting matrix captions with exact pair count summaries {#matrix-caption}

Close every `N × N` matrix figure caption with two quick anchor facts: the exact count of ordered pairs displayed (e.g., `12` cross-genome pairs after `drop_self_links = TRUE`, versus `16` total cells) and the ordering rule applied to both axes (phylogenetic clade, genome size, or isolate sampling order). That compact discipline makes complex comparative grids immediately self-contained.
