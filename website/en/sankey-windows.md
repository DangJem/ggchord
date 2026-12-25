Real comparative alignments often concentrate their strongest homology inside one `20–40 kb` locus buried inside a much larger bacterial chromosome or bacteriophage. Plotting uncropped full-length molecules on both mirrored columns wastes vertical height on blank flanks and compresses the homologous ribbons into narrow slits. **`layout_sequences(windows = ...)`** zooms both mirrored banks straight into your target intervals while preserving authentic `1..L` genomic ticks and marking genuinely truncated ends honestly with **`geom_seq_break()`**.

## Crop a focal sequence honestly and mark true breaks {#crop}

A window table specifies four canonical columns: **`instance_id`** (unique slot identifier), **`seq_id`** (source accession), **`start`**, and **`end`** (1-based closed ascending coordinates). Here **A** spans `1,000 bp` in the source table while **B** spans `800 bp`. Cropping only **A** to `120..480` gives both outgoing homology ribbons (`A 180–340` → `B 220–380` and `A 320–440` → `B 460–580`) substantially crisper resolution on both mirrored banks:

{{example:sankey-window-crop}}

Verify three geometric invariants across the left (`full`) and right (`crop`) panels:

1. **Displayed ticks preserve authentic coordinates:** On the cropped panel, **A**'s ruler spans **`120..480`** on both query and subject columns—never reset to `1..361`. Readers trace every ribbon boundary directly back to the original uncropped record.
2. **`geom_seq_break()` marks ONLY genuinely cropped edges:** Notice the `double_slash` break glyphs appear **exclusively** on **A**, whose displayed interval genuinely omits upstream (`1..119`) and downstream (`481..1000`) bases. Full-length **B** stays clean with zero break marks—never add break glyphs as decoration on uncropped sequences!
3. **Proportional length reflects window span:** Under `length_mode = "proportional"`, cropping **A** from `1,000 bp` down to `361 bp` shortens **A**'s rails relative to uncropped **B** (`800 bp`). If you want both rails balanced in height, crop **B** around its homologous locus too (`200..620`), or switch explicitly to `length_mode = "equal"` and state that rescaling in your figure caption.

Remember one structural boundary separating `coord_sankey()` from `coord_collinear()`: **`segment_gap` is unsupported on `coord_sankey()`**. Each window row renders as its own mirrored slot across both left and right banks rather than stitching fragments side by side onto one broken horizontal row.

## Crop two real bacteriophages around conserved loci {#real-window}

Next, apply window cropping to real viral genomes from `genome_comparison_example`: **MT108731.1** (`20,000–55,000 bp`) and **MT118296.1** (`1,000–32,090 bp`). Before passing `hits` into `geom_link_ribbon()`, filtering strictly to matches contained inside both windows keeps every painted band auditable and complete:

{{example:sankey-real-locus-window}}

Look how clearly the `dplyr::inner_join()` + `filter(start >= w1, end <= w2, start2 >= v1, end2 <= v2)` pipeline documents the exact selection contract directly in script form:

- **Strict containment avoids misleading clipped ribbons:** Every yellow high-identity ribbon shown across the corridor corresponds to an intact, completely visible BLAST HSP inside the chosen windows.
- **Keep full uncropped tables for global summary metrics:** Treat `wins` strictly as a **display lens**. Whenever reporting total shared base pairs, average identity, or CDS count in manuscript prose, compute statistics from the untouched source tables—never solely from rows remaining after window cropping!
- **Document excluded boundary hits honestly:** If an important locus straddles a cropped edge (`start < w1` or `end > w2`), note explicitly in your caption how many partial alignments were excluded—or widen the window bounds by `5–10 kb` so the complete syntenic block sits comfortably inside both breaks.

## Window compatibility between `coord_sankey()` and `coord_collinear()` {#window-table}

| Window capability | `coord_sankey()` | `coord_collinear()` | Key note |
| --- | :---: | :---: | --- |
| `windows` (`instance_id`, `seq_id`, `start`, `end`) | Supported | Supported | Mirrors each window across left and right banks |
| Authentic `1..L` ticks preserved | Supported | Supported | Never re-indexes cropped window back to `1` |
| `geom_seq_break()` on true cropped ends | Supported | Supported | Only mark edges where `start > 1` or `end < length` |
| `segment_gap` (fragmented row) | Not supported | Supported | Use `coord_collinear()` for side-by-side broken rows |
| Combined with `group_by` + `group_gap` | Supported | Supported | Groups stay aligned symmetrically on both banks |

## Keeping mirrored `"left:"` / `"right:"` instance IDs straight when windowing {#window-instances}

When combining `layout_sequences(windows = ...)` with `coord_sankey()`, note how `ggchord` keeps display identity unambiguous: uncropped sequences carry `"left:<seq_id>"` and `"right:<seq_id>"`, while **windowed plots preserve your window `instance_id` cleanly across both query and subject columns**. Always keep `instance_id` values globally unique inside `wins`, avoid embedding colons unnecessarily in custom window names, and check `diagnose_ggchord()` whenever mixing cropped windows with per-bank `geom_gene_label()` annotations.

## Quick checklist before publishing windowed Sankey figures {#window-checklist}

1. **Check that `start > 1` or `end < length` before drawing `geom_seq_break()`:** Full-length plasmids and complete phage genomes should never display fake double-slash breaks.
2. **Confirm both banks keep readable height after cropping:** Pair windowing with `layout_sequences(gap = 12)` and moderate `column_gap` (`45–60 mm`) so short cropped loci do not leave wide empty corridors.
3. **Verify `hits` contains no stray links outside window limits:** Filter explicitly in `dplyr` before rendering so every displayed ribbon matches visible ticks cleanly.
4. **Always report global counts from uncropped tables:** Separate display window objects (`wins`, `hits_in_window`) from analytical source objects (`seqs`, `hits`, `genes`) so no statistical summary is silently truncated.
5. **Re-check `length_mode` honestly:** If a cropped `10 kb` locus sits beside an uncropped `100 kb` chromosome under `"proportional"`, either crop the partner chromosome too or note any `"equal"` scaling prominently in the figure legend.

## Designing matched homologous windows across unequal genomes {#matched-windows}

When comparing a **`5 Mb` bacterial chromosome** against a **`45 kb` integrative plasmid**, plotting both molecules uncropped leaves the plasmid invisible as a microscopic `1 mm` dot beside a towering chromosome rail! The honest, publication-grade remedy is **windowing the chromosome strictly around the homologous integration site** (say `1,480,000–1,540,000 bp`, spanning `60 kb`—comparable in scale to the `45 kb` plasmid) while leaving the plasmid complete (`1–45,000 bp`). Under default `length_mode = "proportional"`, both rails now stand at harmonious height, **base-pair ticks stay 100% honest** (`1,480,000..1,540,000` vs. `1..45,000`), and **only the chromosome receives `geom_seq_break()` marks** on its two genuinely truncated ends!

## Handling repeated window copies cleanly without colliding labels {#repeated-windows}

Suppose you want to display two separate loci from the same chromosome (**`Chr_A_locus1`: `100,000–140,000`** and **`Chr_A_locus2`: `850,000–890,000`**) stacked above a target plasmid **`pX`**. Simply supply two rows sharing `seq_id = "Chr_A"` inside `wins` with globally unique `instance_id` values (`"Chr_A_locus1"`, `"Chr_A_locus2"`), and map `instance_id` and `instance_id2` explicitly inside `geom_link_ribbon()`. Both loci mirror cleanly across query and subject columns with genuine break glyphs and exact source coordinates—letting readers compare two distant genomic islands on one compact Sankey page without inflating source sequence counts.

## Common mistakes when filtering hits for windowed Sankey plots {#window-filter-pitfalls}

- **Forgetting to filter `start2`/`end2` as well as `start`/`end`:** On a mirrored Sankey plot, filtering only the query column leaves stray subject hits extending beyond the cropped subject window! Always check both pairs (`start >= w1, end <= w2, start2 >= v1, end2 <= v2`), exactly as demonstrated in `sankey-real-locus-window`.
- **Joining `wins` without renaming the subject bounds:** In `dplyr::inner_join()`, rename the second join columns (`v1 = start, v2 = end`) so query and subject window bounds stay cleanly separated inside the same pipeline.
- **Applying `geom_seq_break()` before calling `layout_sequences(windows = ...)`:** Order inside `+` does not hurt, yet always verify visually that break glyphs appear *only* on edges where `start > 1` or `end < length`—never on full-length partner molecules.

## Combining windows with `geom_gene()` annotations cleanly {#window-genes}

Whenever overlaying CDS arrows from `read_gff3()` onto a windowed Sankey plot, filter `genes` to the exact same `[w1, w2]` window bounds (`start >= w1, end <= w2`) just as you filtered `hits`. Unfiltered coding arrows dangling past a truncated `geom_seq_break()` glyph look careless and confuse readers checking exon boundaries. For partially overlapping terminal genes you *intentionally* want to display, trim them explicitly (`pmax(start, w1)` / `pmin(end, w2)`) and note the partial truncation inside the figure legend so every rendered arrowhead stays honest to the underlying annotation record!

## Preserving reproducible window bounds inside version-controlled scripts {#window-repro}

Avoid adjusting window edges interactively without logging them clearly. Store `wins` as a dedicated readable table right near the top of your R script (`start = c(20000, 1000)`, `end = c(55000, 32090)`), accompanied by a brief comment naming the biological landmark anchoring each boundary (such as `"upstream of terminase"` or `"end of structural cassette"`). Six months later, reviewers and collaborators will instantly understand *why* those exact base coordinates were framed.
