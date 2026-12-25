Unlike linear collinear tracks (which offer only `positive`/`negative` sides) or circular rings (which offer `outside`/`inside`), **`coord_grid()` supports quantitative and categorical tracks along all FOUR sides of the alignment matrix**: **`"top"`**, **`"bottom"`**, **`"left"`**, and **`"right"`**—turning sequence grids into multi-dimensional annotation dashboards.

## Top column occupancy bar + bottom discrete motif strip {#top-bottom}

Verified directly against `R/grid-track.R`, **column tracks** (`side = "top"` or `"bottom"`) map **`pos`** (matching alignment `column`) plus **`y`**. Below, `top_occ` plots column occupancy (`0–100%`) above the DNA alignment while `bot_reg` plots categorical region tiles (`EcoRI site`, `Spacer`, `Core`) cleanly underneath—using `scale_for(..., tracks = ...)` so each track keeps its own independent Y axis and legend:

{{example:grid-top-bottom-tracks}}

Notice one subtle detail caught straight from running this script: **`geom_track_tile()` requires `y = 1` (or another constant row value)** alongside `pos` and `fill`—and setting `scale_for(scale_y_continuous(NULL, breaks = NULL), tracks = "bot_reg")` hides unnecessary Y ticks on a single-row categorical strip cleanly!

## Left gap-percent + right non-gap length row tracks {#left-right}

Now look at the other two edges! **`row` tracks** (`side = "left"` or `"right"`) plot per-sequence metrics returned by `alignment_statistics(aln, margin = "row")`. Crucially, verified straight from `R/grid-track.R`, **row tracks map `seq_id` (NOT `row_id`!) plus `y`**:

{{example:grid-left-right-tracks}}

Look how immediately informative those flanking horizontal bars are: `S4` carries `2` gaps (`13.3%` red bar on the left, shorter `13`-base bar on the right), `S2` carries `1` gap (`6.7%` left, `14`-base right), while ungapped `S1` and `S3` reach full `15`-base length with zero gap bars!

## Exact mapping contract for all three grid track scopes {#track-contract}

| Track scope | Allowed `side` | Required `aes()` roles |
| --- | --- | --- |
| Column track | `"top"`, `"bottom"` | `pos`, `y` (plus optional `fill` / `colour`) |
| Row track | `"left"`, `"right"` | `seq_id`, `y` (NOT `row_id`!) |
| Cell track | Overlay inside grid | `seq_id`, `pos`, `y` |

## Troubleshooting four-side grid tracks {#tracks-troubleshoot}

- **Error `unsupported role row_id` on left/right row tracks:** Replace `aes(row_id = row_id, ...)` with **`aes(seq_id = seq_id, ...)`**.
- **Error `Track input: missing required mapping: y` on `geom_track_tile()`:** Add a constant `y = 1` column and map `aes(pos = pos, y = y, fill = region)`.
- **Error `choose top, bottom, left or right for a grid`:** Do not pass `"positive"`/`"negative"` or `"outside"`/`"inside"` on `coord_grid()`.
- **Discrete tile track overrides alignment colours:** Wrap the tile track's `scale_fill_manual()` strictly inside `scale_for(..., tracks = "bot_reg")`.

## Why four-side tracks unlock complete MSA diagnostic dashboards {#four-side-why}

Think about the four fundamental questions a reviewer asks when opening any alignment figure: *Which columns are conserved?* (**`side = "top"`**), *Which biological motif or domain spans these columns?* (**`side = "bottom"`**), *Which sequences carry heavy missing gaps?* (**`side = "left"`**), and *What is each sequence's true ungapped length?* (**`side = "right"`**). Having all four orthogonal margins available natively inside `layout_track()` turns one compact grid into a complete publication summary without stitching separate plots by hand.

## Scoping independent tracks cleanly with `scale_for()` {#grid-scale-isolation}

Whenever stacking two quantitative tracks simultaneously—such as `Occ (%)` (`0..100`) on `"top"` alongside `Gap %` (`0..25`) on `"left"` and `Bases` (`0..16`) on `"right"` (`grid-left-right-tracks.R`)—**every single track must own its own `id` and its own `scale_for(..., tracks = "...")` call**. Without explicit scoping, a single global `scale_y_continuous(limits = c(0, 100))` would force your `0..25%` gap bar to shrink down to a tiny sliver while stretching your `0..16` length bar awkwardly!

## Building clean discrete annotation strips on `side = "bottom"` {#bottom-tile-strip}

Notice how refined the bottom strip in `grid-top-bottom-tracks.png` looks: setting `thickness = 6`, `gap = 2`, a constant `y = 1` column inside `geom_track_tile(aes(pos = pos, y = y, fill = region))`, and `scale_for(scale_y_continuous(NULL, breaks = NULL), tracks = "bot_reg")` produces a crisp, museum-grade domain bar directly beneath every alignment column—showing `EcoRI site`, `Spacer`, and `Core` cleanly beside column numbers.

## Avoiding the #1 row-track mistake: `seq_id` vs. `row_id` {#seqid-not-rowid}

Because `alignment_statistics(aln, margin = "row")` returns *both* `seq_id` and `row_id` columns, many users instinctively write `aes(row_id = row_id, y = nongap)` when adding a left or right row track—only to hit `unsupported role row_id`. Verified straight from `R/grid-track.R`, **always map `aes(seq_id = seq_id, y = ...)`** on `"left"` and `"right"` tracks so `ggchord` binds each horizontal bar reliably back to its canonical displayed sequence!

## Balancing `thickness` and `gap` across four-side tracks {#combine-four-sides}

Because track thicknesses are measured in physical millimetres, keep top conservation strips slim (`10–14 mm`), bottom categorical motif bars ultra-slim (`5–8 mm`), and flanking left/right QC bars compact (`12–18 mm`). Leave `gap = 2–3 mm` between the track edge and the alignment cells so dark tile borders never fuse into column bars or row labels.

## Stacking multiple tracks along the same side {#stack-same-side}

Need *both* `occupancy` (`0–100%`) and Shannon `conservation` (`0–100%`) stacked neatly above the alignment? Simply declare two `layout_track()` calls on `side = "top"` with unique `id` values (`"occ"`, `"cons"`), bind each `geom_track_col()` via `track = ...`, and isolate their legends with `scale_for()`. Each track sits cleanly in its own non-overlapping horizontal lane!

## Choosing `geom_track_col()`, `geom_track_area()`, or `geom_track_tile()` on grids {#grid-track-geoms}

Match geom to discrete column biology: use **`geom_track_col()`** for per-column occupancy, entropy, or per-row length/gap bars (clean vertical separation matching discrete cells); use **`geom_track_tile()`** for categorical catalytic-site strips, secondary-structure states (`H`/`E`/`C`), or exon boundaries; reserve **`geom_track_area()`** for smoothed sliding-window metrics on wide `100+`-column overviews where discrete bars would look razor-thin.

## Checking legend placement when combining tile tracks with alignments {#track-legend-place}

Notice in `grid-top-bottom-tracks.png` how cleanly the `Region` legend (`Core`, `EcoRI site`, `Spacer`) sits along the far right margin because `scale_fill_residue(..., guide = "none")` suppressed the redundant nucleotide legend! Whenever adding a categorical tile track, always double-check your `ggsave()` width so the discrete legend breathes comfortably beside the rightmost column.

## Computing row-track summaries with `alignment_statistics()` and `dplyr` {#row-track-prep}

Preparing both flanking row tracks (`side = "left"` and `side = "right"`) takes literally one call: `row_stats <- alignment_statistics(aln, margin = "row")`. That single returned table supplies `seq_id`, `n_nongap`, `n_gap`, `gap_fraction`, `occupancy`, and `entropy` ready to feed straight into `geom_track_col()` without hand-writing `nchar(gsub(...))` loops! Remember to multiply `gap_fraction` by `100` whenever labeling the axis `Gap %`.

## Understanding why `side = "left"` bars grow leftward away from the matrix {#left-bars-dir}

Look closely at `grid-left-right-tracks.png`: on `side = "left"`, the `Gap %` zero baseline hugs the alignment rows while higher gap percentages extend **leftward** toward `20%`; symmetrically, on `side = "right"`, the `Bases` zero baseline hugs the alignment edge while longer sequences extend **rightward** toward `15`. That outward symmetry makes comparing flanking metrics intuitive without crossing lines over the sequence matrix.

## Combining `geom_track_point()` or `geom_track_line()` on wide alignments {#grid-track-points}

When an alignment stretches past `60–100` columns, continuous column bars pack narrowly side by side. Swapping `geom_track_col()` for `geom_track_line()` or `geom_track_point()` inside `side = "top"` keeps smooth trends—such as sliding-window hydropathy scores (Kyte–Doolittle) or predicted disorder probability—airy and readable without ink-heavy solid blocks dominating the upper margin.

## Adding a bottom track on wrapped multi-block alignments like `case-grid.R` {#wrap-bottom-track}

Whenever `layout_grid(columns_per_line = 30)` wraps a `60`-column alignment into two blocks, every `side = "top"` and `side = "bottom"` track automatically slices cleanly to match each block's exact columns (`1..30` on block `1`, `31..60` on block `2`)! You define `layout_track("motif", side = "bottom", ...)` once, and `ggchord` renders matching catalytic-site markers neatly under every wrapped line.

## Double-checking axis limits across flanking tracks {#lr-limits}

On `grid-left-right-tracks.png`, setting explicit `limits = c(0, 16)` on the right `Bases` track and `limits = c(0, 25)` on the left `Gap %` track anchors every bar cleanly at zero! Never start a length or gap bar track at a nonzero lower limit (such as `limits = c(12, 16)`), which visually exaggerates a tiny `1`-base gap into an apparent four-fold collapse.

## Ensuring `scale_for()` isolates *every* channel (both `y` and `fill`) {#both-y-and-fill}

When adding a categorical bottom strip (`geom_track_tile()`) alongside a numeric top strip (`geom_track_col()`), remember to scope **both** `scale_y_continuous(...)` and any `scale_fill_*()` scale inside `scale_for(..., tracks = "...")`. One missed `scale_for()` wrapper lets the last scale bleed across tracks or overwrite your nucleotide colour palette globally!

## Exporting wide four-side dashboards without slicing outer tick titles {#four-side-margin}

With tracks running along all four margins, outer axis titles (`Gap %`, `Bases`, `Occ (%)`) sit farther from the central grid than normal row names. Always export a trial PDF at exact target inches and inspect all four page edges (`top`, `bottom`, `left`, `right`) at `100%` magnification—nudging `ggsave()` width by `+0.5 in` or tightening `thickness` by `2 mm` keeps every label crisp inside the page.

## Testing four-side track balance inside a square-ish proof {#four-side-balance}

On a compact `15`-column DNA figure carrying all four margins simultaneously (`top`, `bottom`, `left`, `right`), keep individual flanking track thicknesses modest (`6–14 mm`) so the central sequence alignment stays unmistakably larger than every attached summary strip.

## Avoiding duplicate row labels next to `side = "left"` tracks {#left-track-labels}

When a `side = "left"` gap track sits between the accession labels and column `1`, check that your `gap` separation (`2–3 mm`) keeps `S1..S4` cleanly legible without sitting flush against the left zero-baseline edge of the red gap bars.

## Checking `top` track titles on multi-block wrapped grids {#top-track-wrap-title}

On a two- or three-block wrapped alignment with a top conservation track, keep the track Y-axis title terse (`Cons. (%)` or `Occ (%)` rather than `Column non-gap sequence occupancy percentage (%)`) so every block stays clean and balanced vertically.

## Keeping unit labels clear on flanking tracks {#flank-units}

Always append exact units inside each track Y-axis label (`Occ (%)`, `Gap (%)`, `Bases`) so readers never confuse relative percentages with absolute counts when scanning flanking bars quickly.

## Keeping flanking tracks aligned cleanly across wrapped blocks {#wrap-flank-sync}

After wrapping an alignment across two blocks with `columns_per_line`, verify visually that every `top` and `bottom` bar column centers straight over its matching residue tile with zero horizontal drift.
