Real BLAST or PAF comparisons between four or more genomes easily return dozens to hundreds of local alignments. Drawing every raw hit at once turns the interior of a chord circle into an opaque web where neither macro-synteny nor evolutionary relationships stand out.

Rather than manually deleting rows until a plot looks tidy, `ggchord` provides a principled four-step toolkit that preserves scientific provenance at every stage: **explicit filtering and deduplication**, **automatic crossing reduction**, **statistical bundling and density layers**, and **clade grouping with bracketed labels**.

## Untangle crossings automatically with `suggest_sequence_layout()` {#auto-order}

Before removing a single alignment, check whether most of the clutter is caused simply by sequence order or reverse-complement orientations. **`suggest_sequence_layout(sequences, links)`** inspects the interval table, weighs alignment support (`weight = "aligned_length"` by default), and returns recommended `order` and `orientation` (`1` / `-1`) vectors that plug directly into `layout_sequences()`.

Compare a scrambled, reversed layout (**left**) against the automatically suggested order and orientation (**right**) on the exact same four phage genomes:

{{example:chord-auto-order-compare}}

Look at how dramatically the central tangle opens up on the **right**: the major yellow high-identity blocks align cleanly side by side, `MT118296.1` moves adjacent to `MT108731.1`, and `OQ646790.1` flips orientation to eliminate unnecessary twists. You can also pin one focal genome in forward direction via `reference = "MT108731.1"` or tune the imbalance threshold via `min_support`.

## Filter and deduplicate links explicitly {#filtering}

When short, noisy alignments still obscure large conserved syntenic blocks, filter explicitly with **`filter_ggchord_links()`** and remove redundant records with **`deduplicate_ggchord_links()`**—then record the exact thresholds (`min_length`, `min_identity_pct`) in your figure caption or legend subtitle so readers understand what was omitted:

{{example:chord-filter-dedup}}

Unlike silent manual editing, `filter_ggchord_links()` preserves canonical `ggchord_link_df` class metadata and source-evidence tracking. Note also the difference between raw and filtered counts printed right in the panel titles—always inspect row counts before and after filtering so an unexpectedly empty pair is caught immediately rather than mistaken for zero homology.

## Summarize dense hits with `stat_link_bundle()` and `stat_link_density()` {#bundling}

When you want to visualize *every* hit without rendering hundreds of individual overlapping polygons, replace `geom_link_ribbon()` with one or both statistical layers:

- **`stat_link_bundle(bins = 12, min_bundle = 2)`** aggregates neighbouring collinear hits into summary ribbons and exposes **`after_stat(n_members)`** so you can colour or scale bundles by how many original alignments each corridor represents.
- **`stat_link_density(bins = 24, normalization = "pair_max")`** computes binned alignment density across every sequence pair and exposes **`after_stat(density)`** to highlight homology hotspots subtly behind or beneath bundle bands.

{{example:chord-bundle-density}}

Notice that both layers operate directly on the original unmodified `links` table—no manual pre-aggregation loop is needed. Because `normalization = "pair_max"` scales each sequence pair independently relative to its own peak bin, weaker pairwise comparisons stay visible alongside densely aligned close relatives.

## Decision table: choosing the right density-control tool {#density-decision}

Different kinds of clutter call for different remedies. Diagnose the main source of crowding first, then apply the lightest tool that makes the biological story clear without losing scientific honesty:

| Symptom on the canvas | Root cause | Recommended fix |
| --- | --- | --- |
| Thick diagonal braids crisscross the circle center | Poor sequence order or reversed orientation | `suggest_sequence_layout(sequences, links)` into `layout_sequences()` |
| Hundreds of tiny `100–300 bp` noisy hits fog major blocks | Unfiltered raw aligner output | `filter_ggchord_links()` + `deduplicate_ggchord_links()` (document thresholds) |
| Over `50` real collinear hits stack into solid black bars | Too many individual ribbons to read at once | `stat_link_bundle(bins = 12, min_bundle = 2)` coloured by `after_stat(n_members)` |
| Need to show overall hit concentration across all pairs | Overlapping spans hide local hotspots | `stat_link_density(bins = 24, normalization = "pair_max")` |
| Distinct clades blend visually around the circle | Equal `gap` gives no hierarchy cue | `seq_groups(by = ...)` + wider `group_gap` + `geom_seq_group_label(bracket = TRUE)` |

### Practical details for `suggest_sequence_layout()`, filtering, and grouping

1. **Pinning an anchor genome and reading `suggest_sequence_layout()` output:** The returned list contains `order` (character vector of `seq_id` values), `orientation` (named numeric vector of `1` / `-1`), and summary scoring details. Pass `reference = "MT108731.1"` when you want a specific reference genome locked upright at 12 o'clock, then feed `order = layout$order, orientation = layout$orientation` straight into `layout_sequences()`. Treat the suggestion as a clean starting point—you can always swap two neighbouring species manually if your paper follows a phylogenetic tree order.
2. **Reporting `filter_ggchord_links()` transparently:** Every publication figure that filters raw alignments should state the exact criteria in its caption (for example, *"BLASTN hits with length >= 1,000 bp and identity >= 85%; n = 18 of 94 raw records shown"*). Keeping both the unfiltered table (`raw_links`) and filtered table (`clean_links`) as named objects makes those exact counts trivial to print and verify.
3. **Pairing `stat_link_bundle()` with `stat_link_density()` cleanly:** Use `bins = 10`–`16` for crisp macro-corridors on `30–100 kb` phages; increase `bins` slightly when chromosomes span megabases. Setting `min_bundle = 2` hides isolated singletons from the summary ribbon layer while `stat_link_density()` still keeps background hotspots visible across every registered pair.
4. **Never confuse `group_gap` with `windows` or `geom_seq_break()`:** Widening `group_gap` separates *complete* distinct genomes into clade arcs around the ring—it never omits DNA bases. Keep `geom_seq_break()` strictly for cropped display windows introduced via `layout_sequences(windows = ...)`.

## Working cleanly with `seq_groups()` and bracket geometry {#group-tips}

Once `seq_groups()` partitions your sequences into clades, species, or plasmid clusters, three quick tuning choices give the outer brackets a polished publication finish:

- **Control internal order explicitly:** Pass `order = c("Clade A", "Clade B")` to lock clade ordering clockwise starting from `start_angle`—even if factor levels in your metadata table were sorted alphabetically in another order.
- **Tune `gap` vs. `group_gap` as a clear ratio:** Aim for `group_gap` to be roughly `2.5–3.5×` wider than the within-group `gap` (for example `gap = 8°` inside clades and `group_gap = 24°` between clades). Any smaller ratio blurs the visual hierarchy; much wider corridors shrink usable arc length unnecessarily.
- **Pair `geom_seq_group_label()` with `coord_chord(fit = "labels")`:** Bracket arcs and clade names sit outside the sequence labels and tick rulers. Enabling `fit = "labels"` measures their exact bounding boxes automatically so nothing touches the panel border.

## When NOT to collapse dense alignments {#preserve-raw}

Bundling and filtering improve visual clarity, but never replace checking the raw hits when investigating rare rearrangements, mobile gene islands, or single-gene horizontal transfer. Keep a two-stage workflow in your analysis script: build a clean **overview chord** using `filter_ggchord_links()` or `stat_link_bundle()` for the main figure, then inspect any suspicious hotspot at full raw resolution using `layout_sequences(windows = ...)` (covered in [Display windows](chord-windows.md)) or a companion pairwise dotplot. That way, macro readability never hides biologically meaningful exceptions.

## Group related genomes with `seq_groups()` and bracketed labels {#groups}

When comparing sequences from distinct clades, species, or plasmid families, declare group membership once with **`seq_groups(by = "clade", order = c("Clade A", "Clade B"))`** inside `layout_sequences()`, widen the inter-group gap using **`group_gap`** (in degrees on `coord_chord()`), and add **`geom_seq_group_label(bracket = TRUE)`**:

{{example:chord-groups-brackets}}

Read the structure clearly around the ring:

- Within each clade, `A1`–`A2` and `B1`–`B2` stay separated by the tight `gap = 10°`.
- Between `Clade A` and `Clade B`, `group_gap = 28°` opens a crisp visual corridor reinforced by the matching outer arc brackets.
- `position_offset_ends(offset = 1.5, offset2 = 1.5)` nudges the ribbons gently away from the coloured clade bands so every sequence arc stays sharp.

Notice that there is no fake `geom_seq_break()` anywhere in this figure: each of the four sequences displays its complete `1..L` length honestly, and clade separation is conveyed strictly through layout spacing and group brackets. If you later combine clade grouping with real zoomed windows on one or two genomes, `geom_seq_break()` will still appear exclusively at genuine cropped window ends—keeping clade gaps and sequence discontinuities unmistakably separate across the entire circle. Whenever a reviewer asks how many raw hits lay behind a bundled corridor or filtered chord plot, return straight to `raw_links` and print the exact summary table by sequence pair (`dplyr::count(raw_links, seq_id, seq_id2)`) so every visual simplification remains 100% auditable.
