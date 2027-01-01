Multi-genome BLAST or PAF outputs routinely contain dozens to hundreds of raw local alignments. Plotting every hit straight onto stacked rows turns inter-row corridors into an opaque web where macro-synteny disappears.

`ggchord` provides a principled, transparent four-step toolkit for dense collinear comparisons: **automatic crossing reduction**, **explicit filtering and deduplication**, **statistical bundling and density layers**, and **clade grouping with bracketed labels**.

## Untangle rows automatically with `suggest_sequence_layout()` {#auto-order}

Before dropping any alignment, check whether the tangle comes purely from row order or reverse-complement orientations. **`suggest_sequence_layout(seqs, hits)`** weighs alignment support (`weight = "aligned_length"` by default) and returns recommended `order` and `orientation` (`1` / `-1`) vectors that plug directly into `layout_sequences()`:

{{example:collinear-auto-order-compare}}

Compare both panels: on the **right**, `suggest_sequence_layout()` instantly pulls homologous blocks into clean vertical alignment, minimizing crossing corridors across all four phages. You can pin a focal genome forward via `reference = "MT108731.1"` whenever your paper compares everything against one canonical reference.

## Filter and deduplicate alignments transparently {#filtering}

When short noisy hits still obscure major syntenic blocks, filter explicitly with **`filter_ggchord_links()`** and remove redundant records with **`deduplicate_ggchord_links()`**—then print or record the exact thresholds (`min_length`, `min_identity_pct`) and retained counts right in your title or caption:

{{example:collinear-filter-dedup}}

Unlike ad-hoc manual deletion, `filter_ggchord_links()` preserves canonical `ggchord_link_df` metadata and source-evidence tracking so every omission stays auditable.

## Summarize dense hits with `stat_link_bundle()` and `stat_link_density()` {#bundling}

To summarize *every* raw alignment without drawing hundreds of overlapping polygons, use one or both statistical layers directly on the unmodified `hits` table:

- **`stat_link_bundle(bins = 12, min_bundle = 2)`** merges neighbouring collinear hits into summary corridors and exposes **`after_stat(n_members)`** to encode hit count.
- **`stat_link_density(bins = 24, normalization = "pair_max")`** highlights local homology hotspots via **`after_stat(density)`**, scaling each sequence pair relative to its own peak bin so weaker comparisons remain legible.

{{example:collinear-bundle-density}}

## Group clades side by side with `seq_groups()` and bracketed labels {#groups}

In `coord_collinear()`, **`seq_groups(by = "clade", order = c("Clade A", "Clade B"))`** arranges sequences sharing a clade **side by side on one horizontal display row** separated by `gap`, while widening the vertical spacing between clade rows via **`group_gap`**. Pair it with **`geom_seq_group_label(bracket = TRUE, side = "right")`** (keeping `label_layout = label_layout_fixed(side = "positive", offset = 8)` inside the label helper!):

{{example:collinear-groups-brackets}}

Read the layout carefully:

- **`Clade A`** places `A1` and `A2` horizontally across the top row with `gap = 12 mm` between them.
- **`Clade B`** places `B1` and `B2` horizontally across the bottom row, separated vertically by `group_gap = 22 mm`.
- **Zero fake `geom_seq_break()` marks:** All four sequences show their complete `1..L` length honestly; clade separation comes strictly from layout grouping.

## Practical details for crossing reduction, filtering, and grouping {#density-details}

1. **Interpreting `suggest_sequence_layout()` output and pinning a reference:** The returned list contains `order` (character vector of `seq_id` values), `orientation` (named `1` / `-1` vector), and alignment-support scoring metadata. Pass `reference = "MT108731.1"` when you want a specific genome anchored upright on row 1. Treat the automatic layout as a strong starting point—if your manuscript compares strains in phylogenetic tree order, swap neighbouring rows deliberately while keeping any helpful `-1` strand flips that untangle broad blocks.
2. **Documenting `filter_ggchord_links()` honestly in captions:** Every filtered synteny figure should state exact thresholds and sample sizes—for instance, *"BLASTN alignments with length >= 1,200 bp and identity >= 85%; n = 14 of 94 raw records shown."* Keeping both `raw_hits` and `clean_hits` in your script lets you compute `dplyr::count(raw_hits, seq_id, seq_id2)` instantly whenever a reviewer checks missing short matches.
3. **Tuning `stat_link_bundle()` and `stat_link_density()` together:** Start with `bins = 10`–`16` and `min_bundle = 2` on `30–100 kb` bacteriophages so collinear corridors merge crisply without collapsing distinct operons. Pair with `stat_link_density(bins = 24, normalization = "pair_max")` so background hit intensity remains visible across weaker, more divergent genome pairs rather than washing out beneath high-identity relatives.
4. **Understanding `seq_groups()` differences between `coord_collinear()` and `coord_chord()`:** Remember this important geometric distinction! On `coord_chord()`, grouped sequences share one continuous ring separated by wider angular `group_gap`. On `coord_collinear()`, sequences inside each group line up **side by side on one horizontal row** separated by `gap`, while separate groups stack vertically separated by `group_gap`—and `geom_seq_group_label(bracket = TRUE, side = "right")` labels each clade cleanly down the right margin. Keep `label_layout = label_layout_fixed(side = "positive", offset = 8)` inside `geom_seq_group_label()` so label orientation matches the canonical normal API.
5. **When NOT to collapse raw hits:** Never rely solely on filtered or bundled corridors when hunting rare horizontal gene transfers, single-gene inversions, or insertion hotspots. Follow the overview figure with a zoomed display window (`layout_sequences(windows = ...)`) or pairwise dotplot displaying 100% of raw alignments inside the candidate region.

## Density-control decision table {#density-decision}

| Symptom on linear panel | Root cause | Recommended fix |
| --- | --- | --- |
| Diagonal braids crisscross between rows | Suboptimal row order or strand flips | `suggest_sequence_layout()` into `layout_sequences()` |
| Tiny noisy hits fog conserved blocks | Raw unfiltered aligner output | `filter_ggchord_links()` + `deduplicate_ggchord_links()` |
| `50+` collinear hits stack solidly | Too many overlapping polygons | `stat_link_bundle(bins = 12, min_bundle = 2)` |
| Hard to spot alignment hotspots | Overlapping intervals hide density | `stat_link_density(bins = 24, normalization = "pair_max")` |
| Need clade-level multi-genome rows | Flat ungrouped stack hides hierarchy | `seq_groups()` + `group_gap` + `geom_seq_group_label()` |

Keep a clean two-stage audit workflow: present a readable overview with filtering or bundling for the main figure, and inspect any rare rearrangement at full raw resolution inside a zoomed display window (`layout_sequences(windows = ...)`). In multi-clade comparisons spanning more than two genomes per row, trim `geom_seq_label()` font size slightly or center white bold labels directly inside coloured `"band"` backbones so tick labels and row names never collide across tight inter-sequence gaps.

## Auditing density reductions for transparent peer review {#density-audit}

Every time you simplify a dense multi-genome comparison—whether dropping short hits below `1,200 bp` or summarizing `50+` collinear bands into `12` bundles—build a tiny verification step right inside your script before saving the plot:

1. **Print raw vs. retained alignment counts per genome pair:** A concise `dplyr::count(clean_hits, seq_id, seq_id2)` confirms immediately that no distant relative lost *every* ribbon silently after raising `min_identity_pct` from `80` to `85`.
2. **Double-check whether apparent white gaps are true biology or threshold effects:** Compare your filtered panel side by side with `stat_link_density(bins = 24)` on `raw_hits`. If a blank corridor lights up clearly in the density plot, mention that weaker divergent homology in your figure caption instead of calling the region "unique."
3. **Keep `min_bundle = 2` paired with raw hit counts:** Remembering that isolated single-hit matches are omitted from summary bundles (by design) keeps your interpretation strictly honest whenever summarizing complex bacterial or viral cohorts.

## Combining grouping, filtering, and orientation on larger cohorts {#large-cohorts}

When scaling a collinear study up from `4` phages to `8–12` isolates across two or three evolutionary clades, run all four steps in a single predictable pipeline:

1. **Pre-filter noise transparently** with `filter_ggchord_links()` and `deduplicate_ggchord_links()` so short spurious hits do not dominate alignment-support weights.
2. **Optimize order and orientation within each clade** using `suggest_sequence_layout()` (pinning the type strain forward via `reference = ...`).
3. **Partition clades cleanly** via `seq_groups(by = "clade", order = ...)` with wider vertical `group_gap` and right-hand bracket labels.
4. **Replace dense polygon stacks** with `stat_link_bundle()` and `stat_link_density()` whenever individual ribbons begin obscuring one another—while keeping a raw full-resolution zoomed window script ready for verifying rare rearrangements Whenever a reviewer requests a quick sensitivity check, lowering `min_identity_pct` by five points inside the same script confirms immediately whether key conclusions hold steady.
