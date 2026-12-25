Once a spokes plot moves from toy three-sequence tables to real comparative workflows, four engineering questions arrive immediately: **how do you untangle scrambled sequence orders automatically**, **how do you ingest real GFF3 and BLAST files cleanly**, **how do you compare identity subsets side by side with facets**, and **how do you measure and verify rendered coordinates programmatically** before submitting to a journal? This final lesson connects all four workflow pillars on `coord_spokes()`.

## Untangle scrambled stars automatically with `suggest_sequence_layout()` {#auto-order}

Manual trial-and-error ordering becomes tedious fast once you compare four or more viral genomes whose deposited orientations mix forward and reverse strands randomly. Calling **`suggest_sequence_layout(seqs, hits)`** analyzes alignment weight across pairs and returns both a recommended **`$order`** vector and a named **`$orientation`** vector that you plug straight into `layout_sequences()`. Compare a scrambled four-phage star directly against the automatic layout:

{{example:spokes-auto-order-compare}}

Look at the dramatic visual simplification between both panels:

- **Left (scrambled `order` and `orientation`):** Wide yellow homology bands between `MT108731.1` and `MT118296.1` dive downward past `OR222515.1`, forcing huge crossing loops through the lower half of the plot and obscuring which spokes actually align strongly.
- **Right (`suggest_sequence_layout()`):** `MT108731.1` and `MT118296.1` sit immediately side by side as neighbours on the upper-right quadrant, reducing the tangled crossing loop into one clean, self-evident curved wedge!

Remember that `suggest_sequence_layout()` **never mutates your input tables or deletes links**—it computes a purely display-level suggestion (`order`, `orientation`). For a final manuscript figure, always review its suggestion critically: if your laboratory conventionally fixes a reference strain at 12 o'clock, keep `sug$order` cyclically rotated or pass `reference = "MT108731.1"` explicitly to anchor the focal spoke first.

## Build a complete spokes plot straight from GFF3 and BLAST files {#from-files}

In everyday bioinformatics pipelines, you start from raw files rather than pre-packaged data frames. `ggchord` provides clean format readers—**`read_gff3()`** and **`read_blast()`**—that parse real coordinates, feature types, and strand evidence directly into canonical S3 tables ready for `geom_gene()` and `geom_link_ribbon()`:

{{example:spokes-from-files}}

Notice how tidy and transparent the ingestion pipeline remains:

1. **Declare explicit sequence lengths:** Constructing `seqs` from your FASTA index (`read_fasta()` or `data.frame(seq_id, length)`) ensures every spoke ruler reflects the true complete molecule length, not merely the farthest BLAST hit or last CDS annotation.
2. **Filter explicitly in `dplyr` before plotting:** Calling `read_gff3(..., feature_types = "CDS") |> filter((end - start + 1) >= 1200)` and `read_blast(...) |> filter(identity_pct >= 80, (end - start + 1) >= 1000)` keeps filtering rules auditable right in your script rather than hidden inside plotting code.
3. **Separate plotting from searching and parsing:** `ggchord` never runs BLAST or translates sequences silently inside `geom_*()`. Every coordinate shown on the plot traces strictly back to the parsed files in `extdata/tutorial/`.

## Split dense identity tiers cleanly with `facet_wrap()` {#facets}

When a four-genome comparison contains both ultra-conserved syntenic blocks (`>= 90%` identity) and divergent ancestral echoes (`< 90%` identity), plotting both tiers simultaneously on one star can stack pale links behind bright ribbons. Because `coord_spokes()` works natively inside standard `ggplot2` faceting, adding **`facet_wrap(~tier, ncol = 2)`** splits links into clean side-by-side stars sharing the exact same four-spoke coordinate skeleton:

{{example:spokes-facets}}

Keep two practical faceting rules in mind: **give every facet consistent colour limits** (`scale_fill_identity_pct()` locks `[0, 100]` globally so `88%` means the same green across both panels), and **keep `scale_seq_continuous(guide = "none")` on compact comparison grids** when relative ribbon topology matters more than dense duplicate tick numbers. Remember also that rows present in `hits` control facet membership, whereas ungrouped `seqs` appear uniformly inside every facet so readers can compare empty versus dense wedges directly!

## Measure, diagnose, and map source coordinates back to canvas positions {#diagnose}

For automated quality gates, figure tests, or linking interactive tooltips to exact base-pair positions on an exported PDF, `ggchord` exposes three inspection functions operating on the **exact same measured layout engine** used for rendering: **`measure_ggchord_layout()`**, **`diagnose_ggchord()`**, and **`map_ggchord_position()`**.

{{example:spokes-diagnose-query}}

Read two exact API requirements verified against the script output above:

1. **`map_ggchord_position()` requires `source_seq_id` and `source_position`:** Do not pass `seq_id` and `pos`—explicit source column names prevent ambiguity whenever windows or repeated `instance_id` copies exist.
2. **Successful coordinate mapping reports `status = "available"`:** In the returned table, each query row reports display coordinates `x`, `y` (within the `160 × 130 mm` measured PDF canvas) alongside **`status = "available"`** (not `"ok"`). Always check `nrow(diag$issues)` (`0` on this clean star) and verify `status` before piping mapped coordinates into downstream annotations or interactive web overlays.

## End-to-end production checklist for spokes figures {#workflow-checklist}

| Stage | Recommended function | What to verify |
| --- | --- | --- |
| 1. Ingest & filter | `read_gff3()`, `read_blast()`, `dplyr::filter()` | Complete molecule lengths in `seqs`; explicit thresholds logged |
| 2. Untangle | `suggest_sequence_layout()` + `layout_sequences()` | Named `orientation` vector; remove collinear `gap`/`segment_gap` |
| 3. Route & annotate | `geom_link_ribbon(route = "curve", avoid = "smooth")` | Opposite `180°` pairs use `"curve"`; unique `id` + `feature_id` |
| 4. Scale & label | `scale_for()`, `coord_spokes(fit = "labels", clip = "off")` | No merged fill legends; flipped spokes checked for `anchor = "end"` |
| 5. Audit & export | `measure_ggchord_layout()`, `diagnose_ggchord()`, `ggsave()` | `issues = 0`; `status == "available"`; same export size used for check |

## Troubleshooting workflow errors {#workflow-troubleshoot}

- **`map_ggchord_position()` errors about missing columns:** Rename query columns to **`source_seq_id`** and **`source_position`**.
- **Automated script checks `status == "ok"` and fails silently:** Check for **`status == "available"`**, the exact status string emitted by `map_ggchord_position()`.
- **Facet panels shift genome positions or drop a spoke:** Ensure `seqs` carries no `tier` column so every facet inherits all reference spokes uniformly, and only `hits` carries the faceting variable.
- **`suggest_sequence_layout()` picks an inconvenient top genome:** Pass `reference = "<your_focal_seq_id>"` explicitly so ordering aligns cleanly around your narrative reference.

## Deciding when to move beyond `coord_spokes()` as genome count grows {#density-limit}

Every visualization geometry has an honest operating ceiling. On `coord_spokes()`, **`2` to `6` genomes** represent the golden zone: every angular wedge spans at least `60°`, ribbons stay broad and traceable, CDS arrows stack cleanly on both flanks, and long accession labels tuck comfortably around the perimeter. At **`7` to `10` genomes**, wedges shrink to `36°–51°`—consider enabling `facet_wrap(~tier)` to split strong vs. weak hits, turning off secondary tick labels with `guide_seq_axis(sequences = focal)`, and switching `length_mode = "equal"` only if tiny plasmids disappear visually. Above **`10` genomes** with dense all-against-all links, switch directly to **`coord_chord()`** (which devotes the entire circular interior to link density) or **`coord_collinear()`** (which aligns ordered clusters across stacked rows) rather than forcing cramped wedges into an unreadable pinwheel.

## Reproducible export settings matching `measure_ggchord_layout()` {#export-repro}

The single most common reason a spokes plot looks perfect in RStudio yet clips labels in a journal submission is **mismatching preview dimensions and export dimensions**. Physical sizes—gene `thickness`, track `gap`, `offset_along`, `tip_length`, and text `size`—never stretch with the canvas; only the empty radial space between elements expands or contracts! Therefore, once you choose a target journal column width (for example, `160 × 130 mm` for a double-column figure or `12 × 10.5 in` for a full-page flagship), run **`measure_ggchord_layout(p, width = 160, height = 130, units = "mm", device = "pdf")`** and **`ggsave(..., width = 160, height = 130, units = "mm")`** using the **exact same dimensions**. When `diagnose_ggchord(m)$issues` reports `0` issues at that target size, your PNG, PDF, and SVG outputs will match faithfully down to the last millimetre.

## Auditing scientific integrity with `diagnose_ggchord()` before export {#diagnose-details}

Visual inspection alone rarely catches subtle clipping defects or overlapping labels hidden along a tight `30°` diagonal edge when moving from screen to print. Calling **`diagnose_ggchord(m)`** on the measured layout object `m` checks the exact device geometry computed for your target width, height, and DPI (`pdf`, `png`, or `svg`)—verifying label collisions, out-of-bounds text, and invalid mappings programmatically. Treat **`nrow(diag$issues) == 0`** as a practical pre-submission gate: if `diag$issues` returns a non-empty table, inspect the reported issue class and offending layer/label directly rather than blindly shrinking fonts across the entire plot.

## Turning a one-off spokes script into a reusable team function {#reusable-helper}

When your group compares dozens of phage or plasmid quartets using the same visual template, wrap the shared `ggchord()` skeleton inside a compact R helper function accepting `(seqs, hits, genes = NULL, start_angle = 25, inner_radius = 0.25)` rather than copying `60` lines across projects. Keep data reading (`read_gff3()`, `read_blast()`) and filtering thresholds *outside* the plotting helper so every collaborator logs exact biological filters explicitly while still producing uniformly styled spokes figures ready for multi-panel manuscripts.
