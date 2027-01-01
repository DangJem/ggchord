In a mirrored Sankey diagram, labels belong on the **outside** of both columns so the central flow corridor stays 100% dedicated to homology ribbons. Because left and right banks face opposite page margins, mastering **`geom_seq_label()` anchor points**, **bank-aware `geom_gene_label()` with `side = "negative"` / `"positive"`**, **elbow leaders**, and **text wrapping** keeps 16+ full gene descriptions razor-sharp without ever colliding into corridors or clipping at edges.

## Compare `"start"`, `"center"`, and `"end"` anchors for bank titles {#anchors}

Where should sequence names sit on vertical mirrored rails? Compare **`anchor = "start"`**, **`"center"`**, and **`"end"`** side by side:

{{example:sankey-seq-label-anchors}}

Match each anchor to your rail density and annotation layout:

- **`anchor = "start"` (left):** Places **Alpha** and **Beta** cleanly *above* the `pos = 1` head of each column (`offset_along = -4 mm`)—ideal when ribbons and flanking gene arrows fill the entire middle length of both columns (used in `case-sankey.R` alongside horizontal offset and `vjust = 0`).
- **`anchor = "center"` (middle):** Seats labels beside the midpoint of each rail (`side = "negative", offset = 5 mm`). Works smoothly on quiet overview plots with wide corridors, though be sure to push labels outward enough that they clear ticks and outer tracks.
- **`anchor = "end"` (right):** Anchors names directly *below* the `pos = L` arrowhead (`offset_along = 5 mm`). Helpful when top headers sit crowded under a plot title or facet strip—just verify adequate vertical `gap` (`>= 12 mm`) so bottom labels of row 1 never touch top ticks of row 2!

Notice one subtle detail built directly into `R/coord-sankey.R`: when `orientation = "horizontal"` is omitted on vertical `axis = "y"` Sankey views, projected sequence labels align parallel to the vertical column. Whenever plotting **accession names longer than `4–5` characters** (such as `MT108731.1`), explicitly set `label_layout = label_layout_fixed(orientation = "horizontal", ...)` with `hjust = 1` on the left bank and `hjust = 0` on the right bank (exactly like `sankey-intermediate` and `case-sankey.R`) so names read comfortably left-to-right!

## Label only curated key genes outward with elbow leaders {#subset-elbow}

When a genome carries dozens of CDSs where half are `"hypothetical"`, keep **`geom_gene(id = "genes")`** drawing **all** features for full genomic context, filter the label table down to curated markers (`key_labels <- genes[genes$name != "hypothetical", ]`), and attach **`left_labels`** outward-left (`side = "negative", hjust = 1`) and **`right_labels`** outward-right (`side = "positive", hjust = 0`) using stable **`feature_id`** keys:

{{example:sankey-label-subset-elbow}}

Inspect two subtle, high-craft behaviours visible right in this rendered figure:

1. **Both outer flanks stay symmetrical and corridor-free:** **`recA`**, **`dnaN`**, and **`parA`** sit cleanly outside each column on crisp horizontal lines, leaving 100% of the central gap open for future ribbons!
2. **Automatic dashed leaders reveal opposite-strand crossings:** Look closely at **`recA`** and **`dnaN`** on the left column and **`parA`** on the right column: because those labels sit on the far side of the vertical spine relative to their owning gene arrow, `ggchord` (`segment_linetype = "auto"`) **automatically switches the crossing segment to a dashed line** so readers know immediately the leader bridges behind/across the backbone rather than pointing to a gene on the near flank!

## Choosing `label_layout_repel()` with wrapping vs. `label_layout_fixed()` {#repel-vs-fixed}

| Strategy | Best used when | Key parameters | Trade-off |
| --- | --- | --- | --- |
| `label_layout_repel(arrangement = "local", fit = "wrap", ...)` | Production multi-gene Sankey (`10–30` CDSs, as in `case-sankey.R`) | `orientation = "horizontal"`, `wrap = 22`, `max_lines = 3`, `padding = 1` | Zero manual coordinates; adapts cleanly to canvas width |
| `label_layout_fixed(orientation = "horizontal", ...)` | Bank titles or sparse curated callouts | `offset_along`, `side = "negative"` / `"positive"`, `offset` | Millimetre-exact reproducible placement |

Watch how `fit = "wrap", wrap = 22, max_lines = 3` works inside `case-sankey.R`: instead of shrinking long enzyme descriptions down to microscopic `2 pt` text, `label_layout_repel()` wraps them cleanly into neat three-line blocks aligned flush outward away from both spines (`hjust = 1` left, `hjust = 0` right).

## Why `fit = "labels", clip = "off"` matters on mirrored Sankey views {#symmetric-margins}

Unlike a single-column plot where labels extend only rightward, mirrored Sankey figures extend text **simultaneously left AND right** (or top AND bottom on `axis = "x"`). Finishing every plot with **`coord_sankey(..., fit = "labels", clip = "off")`** activates `ggchord_sankey_label_limits()`, which computes **balanced symmetric margins** for both opposite flanks so neither side clips off the PDF border or crushes the other column's text box.

## Checklist before finalizing Sankey labels {#labels-checklist}

1. **Left bank outward = `side = "negative", hjust = 1`; right bank outward = `side = "positive", hjust = 0`:** Memorize that mirror pair for every `axis = "y"` figure.
2. **Use `anchor = "tail"` on `geom_gene_label()` when attaching to strand arrows** (as in `case-sankey.R`) so leaders leave consistently from each arrow's outer edge instead of jumping onto arrowheads.
3. **Always verify `layer = "genes"` matches `id = "genes"`** and both layers map stable `feature_id` keys inside `aes()`.
4. **Leave generous `layout_sequences(gap = 16–20)`** when combining `anchor = "start"` or `"end"` sequence titles with dense flanking labels so neighbouring sequences never bump vertically.

## Troubleshooting colliding, reversed, or clipped Sankey labels {#labels-troubleshoot}

- **Long gene labels spill into the central ribbon corridor:** Flip `side` (`"negative"` for `left:` labels, `"positive"` for `right:` labels) and check `hjust` (`1` left, `0` right) so text expands *away* from the corridor.
- **Outer sequence names get clipped off the left or right edge:** Add `fit = "labels", clip = "off"` inside `coord_sankey()`, lower `column_gap` slightly if total width exceeds canvas, or widen `ggsave(..., width = ...)`.
- **Sequence title sits right on top of vertical spine line:** Switch `label_layout` to `label_layout_fixed(orientation = "horizontal", side = if (col == "left") "negative" else "positive", offset = 2.5)` with `hjust = 1` (left) / `0` (right).
- **Dashed leader line appears unexpectedly on one gene:** That is intentional (`segment_linetype = "auto"`): the gene lives on the far side of the spine from its label. Pass `segment_linetype = "solid"` only if you prefer uniform solid pointers.

## Controlling horizontal label alignment under `axis = "x"` {#horizontal-labels}

When rotating a Sankey diagram into **horizontal banks** (`coord_sankey(axis = "x")`), outward label directions rotate by `90°` right alongside the rails: the **top query bank** (`"left:<seq_id>"`) should push labels *upward* away from the corridor, while the **bottom subject bank** (`"right:<seq_id>"`) should push labels *downward* away from the corridor. Keep `orientation = "horizontal"` inside `label_layout_repel()` or `label_layout_fixed()` so readers still read left-to-right naturally, and use `vjust = 0` along the top edge and `vjust = 1` along the bottom edge so wrapped descriptions grow strictly outward into clean page margin rather than encroaching on ribbons!

## Balancing `offset`, `padding`, and `wrap` on dense viral proteomes {#wrap-tuning}

Look closely at the flagship `case-sankey.R` tuning when placing `16` full viral protein names across `4` sequences: **`offset = 7`** (`mm` off the spine), **`padding = 1`** (`mm` between stacked label boxes), **`fit = "wrap", wrap = 22, max_lines = 3`**, and hairline leaders **`segment_linewidth = 0.18, segment_colour = "#767A73"`**. Those exact ratios keep every label anchored visually beside its owning CDS without generating thick black spiderwebs. If your target canvas narrows from `12 in` down to `8 in`, tighten `wrap` to `16–18` characters and reduce `column_gap` modestly so wrapped blocks stay strictly inside both margins.

## Why filtering redundant labels outperforms shrinking font sizes {#label-curation}

Never treat `size = 1.6` as a workaround for 40 overlapping `"hypothetical protein"` labels. Keep **all** coding sequences visible inside `geom_gene()` for honest genomic context, filter labels exclusively to biologically informative loci (`!grepl("hypothetical|uncharacterized", anno, ignore.case = TRUE)`), and keep comfortable readable text (`size = 3.0–3.5`). Readers appreciate seeing *five* crisp, instantly readable landmark names far more than *forty* microscopic illegible specks!

## Exporting crisp labels identically across PNG, PDF, and SVG {#label-export}

Text widths vary subtly across graphics devices (standard `png()` vs. `pdf()` vs. `svglite()`). Always inspect the **exact device and dimensions** you plan to submit to the journal—running `measure_ggchord_layout(p, width = ..., height = ..., units = "mm", device = "pdf")` catches borderline edge clips early before final upload.

## Deciding between `anchor = "tail"` and `"center"` on `geom_gene_label()` {#gene-anchor-choice}

When connecting horizontal outer labels back to vertical CDS arrows inside `coord_sankey()`, **`anchor = "tail"`** (used in `case-sankey.R`) attaches every elbow pointer to the outer edge of each arrow rather than piercing through the pointed tip—producing cleaner spacing whenever two neighbouring genes sit head-to-head on opposite strands. By contrast, **`anchor = "center"`** (the default on `sankey-label-subset-elbow`) works cleanly on sparse curated subsets where adjacent arrows sit well apart, letting readers follow straight horizontal stems right to each gene's midpoint.

## Quick visual check before signing off on Sankey typography {#typo-check}

Before sending any Sankey figure to collaborators, glance rapidly down **both** outer columns from top to bottom: verify that no left-bank string nudges past `column_gap` into the ribbons, no right-bank accession clips off the right border, no wrapped block truncates awkwardly beyond `max_lines`, and every pointer line joins its intended gene unambiguously without jumping silently across two crowded lanes. Remember to set `segment_linetype = "auto"` so opposite-strand crossings signal themselves honestly with crisp dashed leaders!

When exporting final Sankey figures containing 15+ wrapped gene names, consider a subtle warm cream paper background (`#FFFCF5`, matching `case-sankey.R`) paired with neutral `#767A73` elbow pointers so dense text stays gentle on the eye in both printed journals and desktop PDF viewers. Adding a concise subtitle naming the source genomes and filtering rule completes the editorial finish cleanly.

Whenever revising a manuscript figure for a narrower journal column, lower `wrap` and `offset` gently before reducing font size so wrapped gene labels remain effortless to scan at final print scale.

That single habit guarantees clean, legible labels on both mirrored columns across every journal aspect ratio without repeating manual layout adjustments.
