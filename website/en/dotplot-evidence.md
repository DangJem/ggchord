Raw BLAST or PAF alignments routinely bundle hundreds of short, low-identity noise hits alongside major syntenic diagonals. Before drawing, you can screen matches cleanly with either standard **`dplyr::filter()`** verbs or the dedicated **`filter_ggchord_links()`** helper—and always document your cutoff right inside the script and figure caption so empty space is never mistaken for missing homology.

## Filter with `dplyr::filter()` and map two quantitative metrics {#after}

Starting from three synthetic matches spanning `21`, `6`, and `12` alignment columns, calling `dplyr::filter(hits, alignment_length >= 10)` drops the `6`-column fragment cleanly. On the two retained HSPs (`95%` and `75%` identity), mapping **`colour = identity_pct`** and **`linewidth = alignment_length`** inside `geom_dotplot_segment()` communicates both sequence similarity and match length simultaneously:

{{example:dotplot-length-filter}}

Notice how keeping the exact column predicate inside `dplyr::filter()` makes your filtering logic instantly transparent to any R user. When a single numeric cutoff is all you need, `dplyr::filter()` keeps scripts terse, readable, and easy to audit alongside `nrow(hits)` before and after.

## Dedicated multi-criteria screening with `filter_ggchord_links()` {#helper}

When screening real BLAST or PAF alignment tables across several biological criteria at once, **`filter_ggchord_links()`** provides one concise, typed interface covering `min_identity_pct`, `max_identity_pct`, `min_length`, `max_evalue`, `min_bitscore`, `min_query_coverage`, `min_subject_coverage`, `keep_pairs`, `drop_self_links`, and `sort_by`. Watch how calling `filter_ggchord_links(raw_links, min_identity_pct = 90, min_length = 1500, drop_self_links = TRUE, sort_by = "alignment_length")` trims the `78`-HSP phage dataset down to the `4` strongest cross-genome anchors:

{{example:dotplot-filter-helper}}

Notice one exact detail verified against `R/`: `sort_by` must name an **existing column** in your link table (such as `"alignment_length"` or `"identity_pct"` in `flagship_dotplot_example$links`, rather than a guessed name like `"length"`). Passing `drop_self_links = TRUE` also removes every diagonal self-comparison cleanly in one flag without hand-coding `seq_id != seq_id2`.

## Compare continuous versus binned `scale_colour_identity_pct()` {#identity-scale}

Raw identity percentages cluster tightly between `80%` and `100%` on closely related phages and organelles, which often makes a naive linear blue-red ramp look almost flat yellow. `scale_colour_identity_pct()` ships with perceptually balanced breaks (`0, 50, 80, 90, 95, 100`) tailored specifically to genomic alignments. Compare **`binned = FALSE`** (smooth interpolation) against **`binned = TRUE`** (crisp discrete steps separating `90–95%` from `95–100%` cleanly):

{{example:dotplot-identity-scale}}

Pair colour with `scale_linewidth_continuous(name = "Span (kb)", range = c(0.4, 1.8))` whenever you want both match **quality** (colour) and match **extent** (thickness) readable at a glance. Keep the upper linewidth bound restrained (`<= 2.0`) on dense matrices so long high-identity diagonals never blot out tiny nearby inversions.

## Keep one row per observed HSP {#summaries}

Never pass merged or bundled intervals into `geom_dotplot_segment()` as if they were single continuous alignments. Bundling tools such as `bundle_ggchord_links()` and `stat_link_bundle()` exist for wide ribbon overviews (`3.2`–`3.5`), where collapsing nearby hits simplifies visual clutter. Inside a dot plot, merging two neighbouring HSPs hides the real unaligned indel gap between them—always keep **one row per observed HSP** for `geom_dotplot_segment()` and **one observed coordinate pair per row** for `geom_dotplot_point()`.

## Auditing filtered counts transparently {#audit-filter}

Whenever an expected diagonal disappears after applying `filter_ggchord_links()`, print a quick grouped summary (`dplyr::count(seq_id, seq_id2)`) before and after filtering. Seeing `(MT108731.1, OQ646790.1)` drop from `14` hits down to `0` under `min_identity_pct = 90` immediately confirms your threshold—not a broken join or misspelled `seq_id`—emptied that cell. Paste the exact cutoff right into the subplot title (e.g. `n = 4` after filtering) so reviewers never guess how many matches were dropped.

## Troubleshooting evidence filtering and scales {#evidence-troubleshoot}

- **Error `filter_ggchord_links(): sort_by column not found`:** Pass an exact column name present in your data frame (e.g., `"alignment_length"`, `"identity_pct"`, or `"bitscore"`).
- **Colour legend drops high values silently:** Check whether your `identity_pct` column is stored as a `0..1` fraction instead of `0..100` percentage; `scale_colour_identity_pct()` defaults to `limits = c(0, 100)`.
- **Short high-identity HSPs disappear under thick neighbours:** Draw longer or lower-identity segments first by sorting your data frame before plotting, or keep `linewidth` scaled modestly.
- **Confusing missing `evalue` rows:** Rows with `NA` e-value are dropped when `max_evalue` is specified—verify input format if combining `read_blast()` and `read_paf()` tables.

## Why mapping evidence beats discarding weak hits prematurely {#soft-fade}

During exploratory analysis, keep weaker alignments visible at low `alpha = 0.25–0.35` beneath crisp high-identity anchors before committing to a hard cutoff. Hard filtering belongs in final summary figures where clutter would hide major rearrangements—and only after you verify that weak background diagonals do not harbour a genuine divergent paralog or ancient duplication.

## Complete `filter_ggchord_links()` parameter reference {#filter-ref}

Verified directly against `man/filter_ggchord_links.Rd`, every cutoff parameter is optional and defaults to `NULL` (or `FALSE` for `drop_self_links`), so you apply strictly the biological screens your analysis requires: `seq_ids` keeps only alignments involving selected references; `min_identity_pct` and `max_identity_pct` bracket similarity percentage (`0..100`); `min_length` drops short noisy alignments; `max_evalue` and `min_bitscore` enforce statistical significance; `min_query_coverage` and `min_subject_coverage` restrict hits by fractional reference span; `keep_pairs` narrows to explicit `(seq_id, seq_id2)` pairs; `drop_self_links = TRUE` strips diagonal self-matches; and `sort_by` orders retained rows by an existing numeric column.

## Why drawing order matters when segments cross at breakpoints {#draw-order}

In ggplot2 and `ggchord`, rows appearing *later* in the data frame paint *on top of* earlier rows. If a long, faint `72%`-identity ancient hit sits after a crisp `99%`-identity syntenic block in your table, the weak line paints right across the top of the strong anchor and dulls its brightness! Always sort your filtered links ascending by `identity_pct` (or pass `sort_by = "identity_pct"` / `arrange(identity_pct)`) before calling `geom_dotplot_segment()` so the highest-identity matches always sit cleanly on top.

## Comparing `identity_pct` scaling with colourblind-safe clarity {#cb-identity}

The built-in `scale_colour_identity_pct()` uses a perceptual viridis-inspired navy → teal → lime → bright yellow progression with breaks at `0, 50, 80, 90, 95, 100`. That choice works well in both colourblind vision and grayscale reprints because luminance increases steadily alongside sequence identity—unlike rainbow palettes where `75%` green and `90%` yellow confuse readers instantly. Use `binned = TRUE` whenever your scientific claim hinges on hard thresholds such as `>= 95%` species-level conservation versus `80–90%` genus-level similarity.

## Mapping `linewidth` responsibly without exaggerating tiny indels {#linewidth-honesty}

Remember that `linewidth` is measured in physical millimetres regardless of base-pair zoom level! A `2.5 mm` stroke spanning a `50 kb` phage matrix covers hundreds of base pairs visually on the page, which can bridge right over a real `150 bp` deletion gap and make two separate HSPs look seamlessly fused. Keep `range = c(0.35, 1.5)` for busy multi-genome matrices, and reserve heavier widths (`1.2–2.2`) for clean two-sequence teaching comparisons where gaps sit far apart.

## Auditing `dplyr::filter()` versus `filter_ggchord_links()` side by side {#dplyr-vs-helper}

Use **`dplyr::filter()`** whenever you need bespoke logic unique to your dataset—such as keeping rows matching a regex on `source_hsp_id`, filtering on computed span ratios, or comparing two custom tiers inside `facet_wrap()`. Reach for **`filter_ggchord_links()`** whenever you want standard genomic alignment guards (`min_identity_pct`, `min_length`, `max_evalue`, `drop_self_links`) validated cleanly in one readable call without risking typos in column predicates.

## Screening both ends of an alignment with `keep_pairs` {#keep-pairs}

In a `10`-genome comparison (`100` ordered cells), plotting all pairs at once hides the three comparisons you discuss in the main text. Passing `keep_pairs` into `filter_ggchord_links()` keeps strictly the target ordered `(seq_id, seq_id2)` combinations you specify—preserving exact identity scores, strands, and metadata columns for your focal figure without mutating the archived full alignment table.

## Understanding coverage filters versus raw alignment length {#coverage-vs-len}

A `1,000 bp` HSP represents only `2%` of a `50 kb` phage genome yet `50%` of a `2 kb` plasmid! That is why `filter_ggchord_links()` provides both absolute **`min_length`** (ideal when removing short random noise hits uniformly) and fractional **`min_query_coverage` / `min_subject_coverage`** (ideal when ensuring small plasmids or viral segments align across a meaningful share of their full molecule). State whichever criterion you picked explicitly in your figure legend.

## Avoiding misleading colour saturation in closely related cohorts {#sat-cohort}

When every genome in a hospital outbreak shares `99.5%` to `100%` nucleotide identity, the default `limits = c(0, 100)` scale paints every single segment in the exact same top yellow bin. Passing custom zoomed limits inside `scale_colour_identity_pct(limits = c(95, 100), breaks = c(95, 97, 98, 99, 100))` restores visual resolution cleanly—provided you keep the rescaled legend bold and readable so no reader mistakes a `96%` navy line for `50%`.

## Recording dropped row counts for transparent peer review {#dropped-counts}

Whenever publishing a filtered dot plot, adding one compact summary line inside your analysis log (`retained = 4 / 78 HSPs`) makes future revisions effortless. Reviewers frequently ask whether an apparent rearrangement disappears under stricter E-value cutoffs or whether faint paralogs survive at lower identity; keeping raw and filtered objects side by side lets you answer those follow-up questions accurately in seconds.
