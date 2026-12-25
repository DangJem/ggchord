Long alignments rarely fit neatly across one horizontal strip without shrinking every letter into an unreadable speck. **`layout_grid()`** gives you clean, reversible control over row ordering, multi-line wrapping, inter-row and inter-block spacing, repeated row labels, and phylogenetic row grouping—without altering a single column of your alignment object.

## Complete `layout_grid()` signature and argument roles {#signature}

Verified directly against `man/layout_grid.Rd`, every parameter defaults cleanly so you override strictly what your figure needs:

| Argument | Default | What it controls |
| --- | --- | --- |
| `order` | `NULL` | Character vector setting top-to-bottom row order by `seq_id` |
| `columns_per_line` | `NULL` | Number of alignment columns displayed per wrapped block |
| `gap` | `NULL` | Vertical space between adjacent sequence rows inside a block |
| `block_gap` | `NULL` | Vertical space separating consecutive wrapped blocks |
| `repeat_labels` | `TRUE` | Whether row labels repeat along every wrapped block |
| `group_by` | `NULL` | `seq_groups(by = ..., order = ...)` specification grouping rows |
| `group_gap` | `NULL` | Extra vertical space separating adjacent row groups |

## Reorder rows, wrap blocks, and toggle `repeat_labels` {#order-wrap}

On this `16`-column DNA alignment, setting `order = c("C", "A", "B")` pulls the gapped sequence `C` straight to the top row, while `columns_per_line = 8, block_gap = 4` breaks the alignment into two balanced `8`-column blocks. Compare **`repeat_labels = TRUE`** (left, safest whenever rows carry long names or readers trace motifs across wrapped lines) against **`repeat_labels = FALSE`** (right, cleaner when horizontal width is tight and block height is small):

{{example:grid-order-wrap}}

Notice how both panels preserve exact continuous column numbering (`1..8` on the first block, `9..16` on the second block). Wrapping never resets column indices back to `1`, so every position mentioned in your manuscript text matches the printed tick directly underneath.

## Group sequence rows with `seq_groups()` and bracket labels {#groups}

When comparing proteins across taxonomic clades, supply a **named character vector** to **`seq_groups(by = clade_map, order = c("Primate", "Rodent"))`** (note: verified against `R/`, `seq_groups()` takes `by`, `order`, and `orientation`—not a `data =` argument!). Pair `group_gap = 2.0` with `geom_seq_group_label(side = "right", bracket = TRUE, angle = -90)` and `coord_grid(ratio = 1.0, clip = "off")` so clade brackets sit crisply outside the right edge:

{{example:grid-groups-gap}}

Look how effortless it is to spot lineage-specific substitutions now: columns `4–5` switch cleanly from **`VE`** in `Primate` (`Hu1`/`Hu2`) to **`AD`** in `Rodent` (`Ms1`/`Ms2`), causing `geom_consensus()` below to report honest tie `+` cells! Setting `angle = -90` and `plot.margin = margin(10, 44, 10, 10)` keeps both vertical clade headers cleanly aligned parallel to their brackets without clipping.

## Choosing `columns_per_line` cleanly for print and slide formats {#wrap-rules}

| Target figure width | Recommended `columns_per_line` | Visual result |
| --- | --- | --- |
| Single-column journal figure (`~3.5 in`) | `15`–`25` | Crisp legible letters without shrinking below `6 pt` |
| Double-column journal figure (`~7 in`) | `30`–`50` | Matches `case-grid.R` (`30` cols × `2` blocks) cleanly |
| Wide slide deck (`~10–12 in`) | `45`–`70` | Broad domain context with minimal block breaks |
| Overview strip (`representation = "tile"`) | `100`–`300` | Global indel and domain conservation at a glance |

## Balancing `gap`, `block_gap`, and `group_gap` visually {#gap-hierarchy}

Keep a clear vertical rhythm across wrapped alignments: leave intra-group **`gap`** tight (`0` or tiny hairline) so identical residues stack smoothly into vertical colour columns; set **`group_gap`** moderately open (`1.5–2.5` row units) so clades stand apart clearly; and make **`block_gap`** noticeably wider (`4–6` row units) whenever `geom_logo()` or top conservation tracks ride between wrapped blocks so lower ticks never graze the logo peaks below.

## Keeping `geom_consensus()` aligned across `order` reordering {#consensus-order}

Reordering sequences via `layout_grid(order = ...)` arranges strictly the biological sequence rows while keeping the derived `Consensus` summary row anchored neatly underneath each block. You never need to put `"Consensus"` inside your `order` vector, and changing row order never changes majority votes or column statistics.

## Avoiding common `layout_grid()` wrapping pitfalls {#layout-pitfalls}

If an alignment has `62` columns and you set `columns_per_line = 30`, the third wrapped block carries just `2` lonely columns at full row height. Whenever a trailing remainder holds fewer than ~`5–8` columns, nudge `columns_per_line` gently (for instance from `30` to `31` for `2` crisp equal blocks!) so visual symmetry stays harmonious across the whole figure.

## Planning `plot.margin` and `clip = "off"` with right brackets {#bracket-gap-plan}

Because `geom_seq_group_label(side = "right", bracket = TRUE)` places brackets and rotated text just outside the rightmost column cell, always pair it with `coord_grid(clip = "off")` and a modest right margin (`theme(plot.margin = margin(10, 44, 10, 10))`). On narrow left-hand row labels (`Hu1`, `Hu2`), keeping brackets on the **right** avoids crowding accession names completely.

## Why `order` accepts focal-reference placement for quick scanning {#focal-top}

Whether or not you enable dot-diff mode (`3.8.5`), placing your focal wild-type, human ortholog, or crystal-structure template first inside `order = c("Ref", ...)` gives readers an effortless top-down anchor. Every deletion, insertion, or radical amino-acid substitution in lower rows stands out instantly against that familiar reference baseline.

## Troubleshooting `layout_grid()` and `seq_groups()` quickly {#layout-troubleshoot}

- **Error `unused argument (data = ...)` inside `seq_groups()`:** Pass a **named character vector** directly to `by` (e.g. `seq_groups(by = c(Hu1 = "Primate", ...), order = ...)`).
- **Right-side clade labels get clipped at the page edge:** Add `clip = "off"` on `coord_grid()` and widen `plot.margin` on the right (`margin(10, 44, 10, 10)`).
- **Clade text collides with its own vertical bracket:** Pass `angle = -90` on `geom_seq_group_label(side = "right", bracket = TRUE)` so the label runs cleanly parallel to the bracket.
- **Wrapped blocks crowd tightly into each other:** Increase `block_gap` (for example from `2` to `5`) whenever adding `geom_logo()` or top `layout_track()` strips.

## Keeping row labels readable across large alignments {#readable-rows}

Raw GenBank headers like `gi|14150838|gb|AAK54648.1|AF37` steal half the page width before the first residue tile even begins! Always trim headers cleanly inside R down to concise accession IDs or `Species_Gene` tokens (e.g., `AAK54648.1` or `Q9MBB1`, just as `grid-from-fasta.R` does) so the alignment cells—not redundant database prefixes—own the spotlight.

## Designing clean two-block figures like `case-grid.R` {#two-block-design}

A `60`-column catalytic window wrapped at `columns_per_line = 30` splits symmetrically into two crisp `30`-column tiers—wide enough to show entire secondary-structure helices unbroken, yet tall enough that every amino acid still prints clearly at `7–9 in` journal width. Whenever picking `columns_per_line` for a manuscript figure, try integer divisors (`60 → 30 × 2`, `48 → 24 × 2`, `90 → 30 × 3`) so the final wrapped row finishes flush right with the rows above.

## Knowing when `repeat_labels = FALSE` actually improves readability {#when-norep}

Keeping `repeat_labels = TRUE` (the default) is essential whenever an alignment wraps into `4+` tall blocks or contains `15+` sequences, because readers should never scroll mentally across blank margins to remember row seven. By contrast, when presenting a tiny `3`-sequence alignment wrapped onto just `2` short lines (`grid-order-wrap`), `repeat_labels = FALSE` recovers clean left-hand margin width whenever row order is unmistakably clear.

## Combining `group_by` with phylogenetic clade order {#group-phylo}

Always supply an explicit `order` inside `seq_groups(by = clade_map, order = c("Primate", "Rodent"))` instead of trusting alphabetical sorting. Ordering groups from focal ingroup down to distant outgroup pulls shared derived mutations into crisp vertical blocks and reveals clade-specific indels immediately—matching the top-to-bottom structure of your companion phylogeny figure.

## Checking row-label collisions when `gap` shrinks near zero {#row-label-gap}

Leaving `gap` at `0` keeps tiles flush so identical residues form striking vertical pillars, which looks gorgeous across `4–12` rows. Just inspect the left-hand axis labels once rendered at exact journal dimensions: if your font size feels tight vertically between rows containing `15+` sequences, either bump `gap` subtly (e.g. `0.15` row units) or trim `base_size` gently by `1 pt` inside your theme.

## Auditing `group_gap` vs. `block_gap` on wrapped figures {#group-gap-wrap}

When combining `columns_per_line` wrapping *and* `group_by` row grouping on the same plot, keep **`block_gap` strictly larger than `group_gap`** (for instance `group_gap = 1.5`, `block_gap = 5.0`). That clear size ratio guarantees readers never mistake a *wrapped column jump* (`col 30 → col 31`) for a *taxonomic clade break* inside the same block!

## Reserving `block_gap` for `geom_logo()` and top tracks {#wrap-with-logo}

Every wrapped block repeats its own `geom_logo()` stack and top quantitative track automatically so readers can evaluate conservation directly above the exact residues below. Give `block_gap` generous breathing room whenever stacking both headers together—inspect the gap between the top block's column numbers (`1, 10, 20, 30`) and the bottom block's tallest logo letters before exporting final proofs.

## Comparing visual block counts across long protein families {#block-count-tip}

A `150`-column alignment wrapped at `columns_per_line = 30` yields `5` compact blocks—comfortable on a full-page vertical figure (`8 × 10 in`), yet taller than a standard slide! For horizontal talks, raise `columns_per_line` to `50` (`3` clean rows) and export widescreen (`11 × 6 in`) so every residue remains visible from across the auditorium.

## Keeping `group_by` labels synchronized with `order` {#sync-group-order}

Whenever both `order` and `group_by` are passed inside `layout_grid()`, remember that `group_by` controls clade-level blocks while `order` arranges members *within* each clade. Double-check that every sequence ID named inside `order` appears cleanly in `group_by` so no orphan row drops into an unexpected trailing group.

## Quick layout check before adding overlays {#layout-pre-overlay}

Confirm row order, `columns_per_line`, `group_gap`, and right-side bracket spacing on a clean residue-only grid *before* adding `geom_logo()`, tracks, or motif boxes—catching wrap balance issues early makes every downstream layer click smoothly into place.
