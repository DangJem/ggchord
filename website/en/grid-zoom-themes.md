Once your alignment matrix, logos, and tracks carry the right biology, two quick decisions finish the figure cleanly: **picking the right `theme_ggchord_*()` preset** for your paper or slide deck, and **verifying physical margins via `diagnose_ggchord()`** at the exact dimensions requested by your publisher.

## Compare `minimal()`, `publication()`, and `dark()` themes {#themes}

Compare `theme_ggchord_minimal()`, `theme_ggchord_publication()`, and `theme_ggchord_dark()` directly on the exact same `12`-column protein alignment with consensus row:

{{example:grid-themes-compare}}

Notice how `theme_ggchord_minimal()` and `theme_ggchord_publication()` keep dark residue glyphs razor sharp against bright backgrounds, while `theme_ggchord_dark()` wraps row labels, ticks, and borders cleanly for high-contrast dark slide decks! Always test dark slides in the real projector room before speaking.

## Full `coord_grid()` parameters and viewport zooming {#zoom-api}

| Argument | Default | Purpose |
| --- | --- | --- |
| `ratio` | `1` | Keeps alignment cells square (`1:1`) so glyphs look balanced |
| `xlim`, `ylim` | `NULL` | Non-destructive viewport zoom onto target columns or rows |
| `expand` | `FALSE` | Flush borders tightly framing residue tiles |
| `clip` | `"on"` | Switch to `"off"` whenever adding outer `geom_seq_group_label()` brackets |
| `fit` | `"geometry"` | Fits grid layout tightly inside the panel frame |

## Troubleshooting themes and exports {#zoom-troubleshoot}

- **Right-side brackets clip at the panel edge:** Set `clip = "off"` inside `coord_grid()` and add right `plot.margin`.
- **Grid tiles look tall and skinny instead of square:** Verify `coord_grid(ratio = 1)` is active and adjust `ggsave(width, height)` proportionally to `ncols / nrows`.
- **Glyphs drop to plain colour tiles at print size:** Export wider or lower `columns_per_line` inside `layout_grid()` so cells stay comfortably readable above `6 pt`.

## Zooming non-destructively onto a catalytic pocket via `xlim` and `ylim` {#grid-xlim}

Earlier (`3.8.3`) we noted a subtle pitfall: slicing raw strings with `substr(raw_aln$strings, 316, 335)` resets column ticks back to `1..20`! Whenever you want to zoom cleanly onto columns `316..335` while keeping **real original alignment column numbers (`316..335`)** printed directly underneath, pass the full `aln` object straight into `ggchord(aln)` and zoom via **`coord_grid(xlim = c(315.5, 335.5))`**. Every downstream overlay, logo, and conservation track stays locked to the authentic full-alignment indices!

## Why adding `0.5` padding around integer column limits prevents half-sliced tiles {#half-tile-pad}

Remember that each discrete alignment cell for column `k` spans geometrically from `k - 0.5` to `k + 0.5` centered on integer `k`! Writing `xlim = c(316, 335)` slices the leftmost column `316` and rightmost column `335` right down the middle; writing **`xlim = c(315.5, 335.5)`** captures the complete square border of both edge columns cleanly!

## Auditing physical margins and label collisions with `diagnose_ggchord()` {#grid-diagnose}

Even a spotless `20`-column grid can clip slightly when squeezed down from a `10 in` laptop window into a `3.5 in` single-column journal PDF. Call **`diagnose_ggchord(p, width = 7, height = 4.5, units = "in", action = "report")`** right before saving your final figure so layout feasibility, tick overlaps, and side-track margins are verified deterministically at the exact print size your publisher demands.

## Picking `theme_ggchord_minimal()`, `publication()`, or `dark()` cleanly {#grid-theme-guide}

Use **`theme_ggchord_minimal()`** for fast exploratory work, web tutorials, and clean HTML reports where open whitespace keeps multi-track grids light. Use **`theme_ggchord_publication()`** for print journal PDFs where crisp axes, balanced bottom guides, and restrained typography shine beside companion charts. Reserve **`theme_ggchord_dark()`** exclusively for dark-background talks—always verifying text contrast across hydrophobic tiles on the real projector before going live!

## Choosing `ggsave()` dimensions proportional to `ncols / nrows` {#grid-aspect-calc}

Because `coord_grid(ratio = 1)` locks every residue cell into a strict square, an alignment with `30` columns and `8` rows naturally forms a wide `3.75 : 1` rectangle. Add room for left row names (`~1.2 in`), optional `geom_logo()` + top track (`~1.5 in` per wrapped block), and margins—so `case-grid.R` (`30` cols × `2` blocks) prints comfortably at wide landscape dimensions with crisp, uncramped glyphs throughout.

## Exporting razor-sharp vector PDF and SVG residue grids {#grid-vector-export}

Unlike huge unbinned `k`-mer dot plots carrying hundreds of thousands of circles, typical sequence grids hold just `100` to `2,000` clean vector tiles—saving as tiny, ultra-sharp **PDF (`device = "pdf"`)** or **SVG (`svglite::svglite()`)** files in a split second! Zooming into `300%` on a printed proof still keeps every serif, gap dash, logo curve, and column tick completely crisp.

## Keeping fonts consistent across `ggchord` grids and companion figures {#grid-font-match}

Pass `base_family` directly inside `theme_ggchord_publication(base_size = 11, base_family = "Arial")` (or whichever journal-approved sans-serif font your manuscript uses) so row labels, ticks, track titles, and legends match your companion boxplots and pathway diagrams seamlessly—turning separate R scripts into one cohesive visual monograph.

## Preserving outer annotation space with `clip = "off"` safely {#grid-clip-off}

Keep default `clip = "on"` when zooming tightly with `xlim` / `ylim` so partial cells terminate cleanly on the frame border; switch to **`clip = "off"`** solely when attaching outer `geom_seq_group_label(bracket = TRUE)` clade brackets or long overhang annotations, always pairing it with explicit `plot.margin` headroom so nothing escapes the PDF page box.

## Inspecting `coord_grid()` `fit` modes alongside multi-track alignments {#grid-fit-modes}

By default, `coord_grid()` uses `fit = "geometry"`, packing tiles tightly around the exact residue grid while allowing attached `layout_track()` strips and row names to reserve outer panel margins smoothly. Avoid switching `fit` blindly without checking a rendered preview—always confirm that square tiles (`ratio = 1`) remain perfectly square and no side track shrinks disproportionately.

## Using `map_ggchord_position()` to double-check column pixel anchors {#grid-map-display}

Whenever you build automated SVG tooltips, web viewers, or vector callout lines pointing straight onto residue column `15` inside a complex wrapped alignment, `map_ggchord_position()` bridges exact source coordinates into physical normalized display coordinates at your target `width` and `height`—removing guesswork when positioning external manuscript labels (`A`, `B`, arrow pointers).

## Tuning `base_size` cleanly for readable residue characters {#grid-basesize}

Default `base_size = 11` balances comfortably on `7–9 in` journal figures carrying `15–30` columns per block. When packing `45–60` columns onto a double-column page, lowering `base_size` gently to `9` or `9.5` inside `theme_ggchord_publication(base_size = 9.5)` trims bulky row labels and frees horizontal room so individual residue letters stay noticeably crisper.

## Avoiding stretched or squished `geom_logo()` curves when exporting {#logo-export-ratio}

Sequence logo glyphs draw smooth vector polygons scaled directly to each column's width and track height. If you save a `20`-column logo alignment onto an overly tall portrait canvas (`4 × 9 in`), logo letters compress into awkward needles; match your canvas roughly to the plot's natural horizontal-to-vertical tile ratio (`9 × 5.5 in` for `20 × 6` grids) so every letter stays sculpted and crisp.

## Quick visual check across all three themes before sharing drafts {#theme-draft-qa}

Compare `grid-themes-compare.png` as a quick mental reference: verify row names (`Ref`, `S2`, `S3`) stay crisply separated from column `1`, verify the `Consensus` row reads clearly at the bottom, verify dark letters maintain crisp contrast across every filled tile, and check that the figure background matches your target medium (white/ivory for PDFs, dark charcoal for keynote slides).

## Combining `ggchord_fusion()` zoom-plus-overview panels cleanly {#grid-fusion-overview}

When publishing a `300`-residue enzyme family, show the complete domain landscape along the top panel using `geom_grid(representation = "tile")` (compact colour barcode revealing every conserved block and indel!), and place a zoomed `coord_grid(xlim = c(315.5, 345.5))` panel directly underneath using `"tile_text"` + `geom_logo()`! Combining both levels inside one `ggchord_fusion()` layout gives readers global context and atomic detail together.

## Checking `expand = FALSE` alignment against attached top and bottom tracks {#expand-track-flush}

Keep the default **`expand = FALSE`** on `coord_grid()` whenever attaching `layout_track()` bars or `geom_logo()` stacks! Enabling `expand = TRUE` injects subtle side padding that misaligns tile centers subtly against track borders, creating irritating visual overhang along columns `1` and `L`.

## Keeping `plot.margin` generous for clean journal cropping {#journal-crop-margin}

Leave a calm `8–12 pt` cushion around all four outer edges inside `theme(plot.margin = margin(...))` before exporting PDFs so journal layout software never shaves half a stroke off the rightmost column border or bottom tick label.

## Saving both vector PDF and `300 dpi` PNG proofs {#dual-export-grid}

Journal submission portals accept crisp vector PDFs for final print while co-authors love lightweight `300 dpi` PNG previews for quick chat review; exporting both from the exact same `width`, `height`, and `units` guarantees complete visual parity.

## Testing zoom `xlim` coordinates first {#verify-zoom-map}

Confirm the exact integer column numbers surrounding your catalytic pocket before locking `coord_grid(xlim = c(a - 0.5, b + 0.5))` so your zoomed figure frames both flanking anchor residues intentionally.

## Checking legend wrapping inside narrow single-column exports {#grid-narrow-legend}

When a grid figure includes a discrete motif legend alongside `theme_ggchord_publication()`, inspect whether horizontal legend keys wrap neatly onto one or two clean rows below the panel instead of overflowing the right margin.

## Avoiding mixed `theme()` overrides that break dark-mode legibility {#avoid-mixed-dark}

If switching to `theme_ggchord_dark()` for a conference talk, remove hard-coded `colour = "black"` text overrides from earlier print drafts so axis titles, row names, and ticks adapt automatically to the dark canvas.

## Verifying zoomed `xlim` windows match manuscript residue citations {#zoom-cite-match}

Cross-check the left and right ticks of every zoomed `coord_grid()` panel straight against the residue range quoted in your Results paragraph so both text and figure highlight identical catalytic positions.

## Checking DPI for crisp preview PNGs {#grid-png-dpi}

Save quick chat previews at `144–150 dpi` and final journal raster proofs at `300 dpi` using identical physical inches.
