In linear synteny strips, ribbons establish conservation, rearrangements, inversions, and long-range matches spanning intervening genomes. Choosing the right link geometry turns a crowded stack of bars into an effortless visual story.

This lesson covers every key connection control in `coord_collinear()`: flat forward bands versus twisted inversions, **`route`** modes (`"curve"`, `"straight"`, `"shared"`), **routing matches across intervening rows** with dashed outlines and `curvature`, dual-endpoint colour gradients (**`fill_mode = "endpoint"`** with `fill_from` / `fill_to` and `tip`), and point-to-point links with **`geom_link_line()`**.

## Distinguish forward bands from reverse-strand inversions {#inversion}

In `ggchord`, interval bounds are always ascending (`start <= end`, `start2 <= end2`). Opposite-strand homology is recorded explicitly in **`strand`** and **`strand2`**.

Compare two otherwise identical matches between **A** (`20–50 bp`) and **B** (`25–55 bp`):

{{example:collinear-ribbon-inversion}}

Trace both side edges of each polygon:

- **Left (`strand2 = "+"`):** Start connects to start (`20 → 25`) and end connects to end (`50 → 55`), forming a smooth untwisted forward band.
- **Right (`strand2 = "-"`):** Start pairs with end (`20 → 55`) and end pairs with start (`50 → 25`), creating a crisp central hourglass twist that reveals the inversion immediately without writing `start2 > end2`.

Remember this core reading rule: **one twisted ribbon** signals an inversion inside that individual alignment, whereas **two flat ribbons crossing each other** reveal a change in relative order along the rows.

## Compare `"curve"`, `"straight"`, and `"shared"` routes {#routes}

`geom_link_ribbon()` accepts **`route`** (always written in full because it sits after `...` to prevent partial-match collisions with `fill`):

- **`route = "curve"`** (default): smooth S-shaped cubic curves entering and leaving each horizontal ruler perpendicularly.
- **`route = "straight"`**: crisp trapezoidal polygons joining exact interval boundaries directly—ideal when comparing tight physical collinearity.
- **`route = "shared"`**: channels multiple ribbons through a compact shared corridor for cleaner spacing across multi-row panels.

{{example:collinear-ribbon-routes}}

Notice that every route keeps the exact same anchor coordinates on **A**, **B**, and **C**—changing `route` only adjusts how each band travels between rows.

## Route long-range matches past an intervening row {#cross-row}

In three- or four-genome comparisons, homologous blocks frequently skip one intermediate genome (here `Row1 60–82` ↔ `Row3 62–84` bypassing `Row2`). Putting adjacent-row matches and cross-row matches into **two separate `geom_link_ribbon()` layers** lets you distinguish them visually with distinct colour, `linetype = "dashed"`, and `curvature`:

{{example:collinear-cross-row}}

Using a subtle dashed border on non-adjacent ribbons is the exact visual grammar adopted by the [four-genome collinear flagship](case-collinear.md): readers instantly scan solid adjacent blocks first, then trace dashed cross-row corridors without confusing them for hits on `Row2`.

## Render endpoint colour gradients and directional tips {#gradient-tips}

Standard ribbons use `fill_mode = "solid"` with a single `fill` aesthetic. To emphasize *source-to-target flow* (such as gene transfer or directional duplication), switch to **`fill_mode = "endpoint"`** with **`fill_from`** and **`fill_to`**, and add crisp arrowheads via **`tip = "to"`** (or `"from"` / `"both"`) and **`tip_length`** (in `mm`):

{{example:collinear-ribbon-gradient-tips}}

Respect the strict contract: `fill_mode = "endpoint"` **requires** `fill_from` and `fill_to` (fixed colours or explicit scales) and forbids mixing `fill` on the same layer.

## Connect exact single-base anchors with `geom_link_line()` {#point-links}

When your data consists of paired single positions—conserved catalytic residues, orthologous SNPs, or motif coordinates—use **`geom_link_line()`** with **`pos`** and **`pos2`** instead of inventing fake `1 bp` ribbons:

{{example:collinear-point-links}}

Mapping `colour = pair_type` separates classes cleanly in one compact legend, and `grid::arrow()` adds crisp directed heads along the `"curve"` paths.

## Reference summary of ribbon and line link controls {#link-reference}

| Argument | Layer | Accepted values / units | Practical use |
| --- | --- | --- | --- |
| `strand`, `strand2` (in `aes()`) | Ribbon | `"+"`, `"-"` | Preserves ascending bounds while twisting inverted hits |
| `route` | Ribbon & Line | `"curve"`, `"straight"`, `"shared"` | Switches S-curve, straight polygon, or corridor path |
| `curvature` | Ribbon | Signed numeric (e.g. `0.25–0.35`) | Curves cross-row bands cleanly past intermediate rows |
| `fill_mode` | Ribbon | `"solid"`, `"endpoint"` | Toggles single `fill` vs. dual `fill_from` / `fill_to` gradient |
| `fill_from`, `fill_to` | Ribbon (`"endpoint"`) | Fixed colours or explicit scales | Encodes directional source-to-target transitions |
| `tip`, `tip_length` | Ribbon | `"none"`, `"to"`, `"from"`, `"both"` / `mm` | Adds directional chevron tips at ribbon ends |
| `position_offset_ends()` | Ribbon (`position`) | Signed `offset`, `offset2` (`mm`) | Negative pulls ends away from ticks; positive pushes outward |
| `arrow` | Line | `grid::arrow(...)` | Adds arrowheads to point-to-point connections |

## Interpreting complex linear ribbon patterns on real genomes {#reading-patterns}

Once real phage or plasmid BLAST tables fill a four-row collinear plot, four recurring visual signatures tell almost the entire evolutionary story:

1. **Broad parallel vertical columns:** Conserved core modules in identical gene order across strains—typically structural capsid, portal, or replication cassettes.
2. **Flat diagonal X-crossings between two rows:** Macro-translocations or order swaps where two loci traded positions along one chromosome without inverting strand.
3. **Single hourglass-twisted ribbons:** Reverse-strand inversions (`strand != strand2`) inside an individual alignment record. Note that flipping one entire row via `layout_sequences(orientation = -1)` turns *all* twisted ribbons attached to that row flat—and reveals instantly whether an inversion affects the whole genome or just one isolated cassette!
4. **Wide gap interrupting a collinear band:** Usually marks a species-specific insertion, prophage cargo, or replacement module (such as swapped tail-fiber genes in bacteriophages). Combine ribbons with `geom_gene()` in those gaps to inspect what biological cargo drove the break in synteny.

## Avoiding duplicate hits and self-links in multi-row tables {#duplicates-self}

Before plotting, inspect your alignment table for two subtle data quirks:

- **Bidirectional duplicates (`A → B` and `B → A`):** Some aligners emit symmetric rows for the exact same local alignment. Rendering both silently doubles ribbon opacity and makes one locus appear twice as conserved. Deduplicate upstream with `deduplicate_ggchord_links()` (or keep `seq_id < seq_id2`).
- **Intra-row self-links (`seq_id == seq_id2`):** `ggchord` renders same-row repeats (such as terminal redundancies or tandem arrays) as clean arched ribbons rising above or below the row. Use a modest `alpha = 0.40–0.50` and distinct border colour so intra-genome arches stay clearly separate from inter-row synteny ribbons.

## Three quick tips for clean multi-row ribbons {#ribbon-polish}

1. **Draw wide or low-identity ribbons underneath:** Sorting links before plotting ensures narrow `98%` core matches stay sharp on top of pale `75%` background bands.
2. **Use `position_offset_ends()` carefully on linear rows:** Remember the signed normal convention—negative `offset` pulls ribbon ends inward/away from row strokes cleanly when ticks sit inside the gap, keeping digits crisp and unobstructed.
3. **Never confuse `geom_link_line()` with true intervals:** Whenever alignments carry `start..end` coordinates, always draw `geom_link_ribbon()` so span differences stay honest.
4. **Keep cross-row `curvature` gentle (`0.25–0.35`):** Excessive arching pulls a dashed ribbon far outside the panel borders and widens plot margins unnecessarily; moderate bends separate cleanly from intermediate rows while keeping the figure balanced and compact.

## Choosing between solid, endpoint-gradient, and dashed outlines {#outline-guide}

When a single figure combines several link classes, stick to a disciplined visual hierarchy: keep primary adjacent synteny ribbons filled by `identity_pct` with subtle thin borders (`0.18 mm`), reserve dashed outlines strictly for non-adjacent cross-row jumps so readers never mistake them for hits on intermediate rows, and reserve `fill_mode = "endpoint"` gradients strictly for directional relationships (such as inferred gene transfer from donor to recipient). Assigning each visual encoding one unique job lets reviewers parse even dense four-genome panels effortlessly without squinting at the legend.

## Troubleshooting misaligned, flat, or missing ribbons {#ribbon-troubleshoot}

- **Inverted match fails to twist:** Confirm `strand` and `strand2` are actually mapped inside `aes()`, not left unmapped while swapping `start2` and `end2`. Remember `ggchord` enforces ascending bounds and drives twisting purely from strand polarity.
- **`route` or `fill_mode` ignored or triggers error:** Always spell both argument names in full (`route = "straight"`, `fill_mode = "endpoint"`), because they appear after `...` inside `geom_link_ribbon()`.
- **Cross-row ribbon hides genes on the middle row:** Draw ribbons *first* with `alpha = 0.35–0.45`, give them a dashed outline, and plot `geom_seq_arrow()` and `geom_gene()` *after* so every coding interval on intermediate rows stays sharp and uninterrupted.
