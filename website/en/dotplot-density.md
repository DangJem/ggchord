Real comparative dot plots quickly encounter two practical bottlenecks: **visual crowding** (tens of thousands of overlapping dots or thick HSP bars turning into solid blotches) and **coordinate verification** (confirming exact source-to-display positions programmatically at target print size). Here we pair visual polish across `ggchord` themes with deterministic `diagnose_ggchord()` and `map_ggchord_position()` checks.

## Compare `minimal()`, `publication()`, and `dark()` themes on dot plots {#themes}

Choose your theme to match the exact presentation medium rather than tweaking dozens of manual `theme()` overrides by hand. Compare `theme_ggchord_minimal()`, `theme_ggchord_publication()` (notice its clean horizontal bottom guide leaving maximum width for the matrix!), and `theme_ggchord_dark()` (high contrast for slide decks!) on the exact same two-phage comparison:

{{example:dotplot-themes-compare}}

Pay close attention to the legend strip inside `theme_ggchord_publication()`: moving the `Identity (%)` bar horizontally below the axes works wonders when a square `4 × 4` matrix sits inside a single journal column. On wide slide decks, `theme_ggchord_minimal()` or `theme_ggchord_dark()` keep the vertical legend tucked neatly along the right margin.

## Audit layout issues and query axis coordinates programmatically {#diagnose}

On `coord_dotplot()`, **`diagnose_ggchord()`** measures the full layout at exact physical export dimensions (`width = 6, height = 5, units = "in"`). And notice one essential rule verified straight from `R/`: **`map_ggchord_position()` requires `axis = "x"` or `axis = "y"` on a dot plot**, accepts **`source_seq_id` and `source_position`** columns, and returns normalized `0..1` panel coordinates in `x` (with `y = NA`) for X lookups and in `y` (with `x = NA`) for Y lookups:

{{example:dotplot-diagnose-query}}

Inspect those four real output rows: `Q 1` maps cleanly to `x = 0.000`, `Q 500` maps to `x = 0.4995`, `S 1` maps to `y = 0.000`, and `S 400` maps to `y = 0.4994`—every row reporting `status = "available"` and `issues: 0`. Those exact deterministic numbers let automated pipelines double-check sequence orientation, concatenated cell offsets, and interactive SVG hover anchors without guessing screen pixels.

## Five practical anti-overplotting rules for dense dot plots {#anti-overplot}

| Bottleneck | Best fix in `ggchord` |
| --- | --- |
| `> 50,000` raw k-mer word hits | Aggregate into 2D bins (`geom_tile()` or `geom_point()`) like `case-dotplot.R` |
| Scattered dots burying syntenic HSPs | Draw `geom_dotplot_point(alpha = 0.25–0.35, size = 0.35)` *before* `geom_dotplot_segment()` |
| Low-identity noise crowding diagonals | Filter cleanly via `filter_ggchord_links()` and record cutoff + `n` in caption |
| Thick segments hiding adjacent inversions | Keep `linewidth` upper bound modest (`<= 1.8`) and sort high-priority hits last |
| Huge multi-megabyte vector PDF output | Rasterize dense background layers or use 2D binned tiles before exporting PDF/SVG |

## Exporting sharp dot plots for print and slide decks {#export-qa}

For sparse HSP segment plots and small `k`-mer demos, always prefer vector **PDF (`device = "pdf"`) or SVG (`svglite::svglite()`)** so crisp diagonal hairlines stay razor sharp at `200%` zoom. For massive unbinned `k`-mer point clouds (`100,000+` dots), export `300 dpi` PNG (or switch to binned `geom_tile()` / `geom_point()` before saving PDF) so PDF viewers render instantaneously without choking on hundreds of thousands of vector circles.

## Troubleshooting diagnostics and coordinate lookup {#diag-troubleshoot}

- **Error `map_ggchord_position(): supply a Dotplot axis`:** Always pass `axis = "x"` or `axis = "y"` explicitly on `coord_dotplot()`.
- **Error `missing required column(s): source_seq_id, source_position`:** Rename lookup columns to `source_seq_id` and `source_position` (not `seq_id` / `pos`).
- **Dark theme hides thin cell dividers:** Raise grid border contrast or switch to `theme_ggchord_minimal()` when projecting in bright conference rooms.
- **`status` returns `"unavailable"`:** Verify the queried `source_seq_id` is actually included in `x_order` (for `axis = "x"`) or `y_order` (for `axis = "y"`).

## Understanding how `diagnose_ggchord()` measures dot plots physically {#diag-physical}

Calling `diagnose_ggchord(p, width = 6, height = 5, units = "in", action = "report")` builds the complete plot layout at the exact physical paper dimensions requested for export—not an arbitrary desktop preview pane. It returns a structured diagnostic object whose `issues` table flags any label collisions, clipping risks, or layout feasibility problems immediately. Confirming `nrow(diag$issues) == 0` right before saving final figures turns manual eyeballing into an auditable engineering check.

## Why `map_ggchord_position()` requires `axis = "x"` or `axis = "y"` on dot plots {#map-axis-why}

Unlike a single-axis collinear or circular plot where each base coordinate maps to one unique point `(x, y)` on the rail, a dot plot projects sequences along **two orthogonal axes independently**—so the same `source_seq_id` can exist simultaneously on X (query) and on Y (subject)! Requiring **`axis = "x"`** or **`axis = "y"`** eliminates ambiguity cleanly, returning normalized `0..1` coordinates in `x` (with `y = NA`) for horizontal lookups and in `y` (with `x = NA`) for vertical lookups.

## Using normalized `0..1` lookups to inspect `x_gap` and `y_gap` offsets {#map-gap-check}

Try querying both endpoints of every sequence in a `4 × 4` matrix (`source_position = 1` and `source_position = length`) with `axis = "x"`. Checking that `Q 1` lands near `0.000` and `Q 500` lands near `0.4995` immediately confirms forward orientation (`x_orientation = 1`); flipping `x_orientation = -1` reverses those exact two normalized positions! Automated figure pipelines rely on this exact check to catch accidental axis flips before papers reach proof stage.

## Choosing `minimal()`, `publication()`, or `dark()` by audience {#theme-audience}

Pick **`theme_ggchord_minimal()`** for daily exploratory scripts, clean HTML vignettes, and wide slide layouts where the right-hand vertical identity bar sits cleanly beside a square plot. Pick **`theme_ggchord_publication()`** for journal PDFs and tight single-column figures because its horizontal bottom legend preserves maximum width for diagonals and accession labels. Reserve **`theme_ggchord_dark()`** specifically for dark-background keynote talks—always double-checking cell divider contrast in the real projector room beforehand.

## Balancing background transparency when combining raw points and HSPs {#alpha-balance}

When overlaying faint `k`-mer word matches underneath bright HSP segments (`dotplot-marginal-tracks`), aim for a clear visual figure-ground split: keep background word points small and muted (`alpha = 0.25–0.35`, `size = 0.35`), and render top HSP segments opaque and crisp (`linewidth = 0.8–1.1`). Readers' eyes lock onto primary syntenic diagonals in the first second, then zoom closer to appreciate subtle background repeat texture on demand.

## Verifying colourblind accessibility before finalizing identity scales {#cb-check}

Both the default `scale_colour_identity_pct()` ramp and our paired slate-blue (`#2B5C7A`) versus terracotta (`#B54F39`) strand palette remain cleanly distinguishable under red-green colour deficiency and grayscale printing. Avoid custom rainbow gradients or pure red-vs-green direction palettes where `+` and `-` inversions vanish identically into muddy grey.

## Checking PDF file size and viewer speed for large word-match plots {#pdf-weight}

A dot plot displaying `300,000` individual `geom_dotplot_point()` circles saves cleanly as vector PDF—yet can balloon past `40 MB` and stall manuscript submission portals! Whenever your hit count crosses roughly `30,000–50,000` points, switch to `1 kb` (or `500 bp` / `150 bp`) **2D binned tiles** via `geom_tile()` or `geom_point()` (mirroring `case-dotplot.R`) to slash file size by `98%` while actually *improving* visual density clarity.

## Combining `diagnose_ggchord()` with automated figure-build checks {#diag-ci}

Research groups running reproducible pipelines (`Makefile`, Snakemake, or `targets`) often update genome assemblies months after drafting figures. Embedding a two-line check (`diag <- diagnose_ggchord(p, width = 6, height = 5, units = "in", action = "report"); stopifnot(nrow(diag$issues) == 0)`) catches newly introduced overlaps or unexpected axis issues automatically the instant upstream alignments change—before stale flawed PDFs slip into a manuscript folder.

## Auditing `theme_ggchord_dark()` readability before slide talks {#dark-slide-check}

Dark backgrounds look sleek on calibrated OLED laptops, yet thin muted ticks and low-opacity dots vanish easily under washed-out lecture-hall projectors. If choosing `theme_ggchord_dark()`, bump `geom_dotplot_segment(linewidth = ...)` slightly higher (`1.0–1.3`), avoid dim navy-on-charcoal colour mappings, and verify one exported PNG from a few metres back to ensure every faint inversion stays clear from the back row.

## Handling mixed `geom_dotplot_point()` and `geom_dotplot_segment()` legends {#mixed-legends}

When overlaying monochrome `k`-mer word hits underneath identity-coloured HSPs, leave `geom_dotplot_point()` with a fixed `colour` (outside `aes()`) so it never clutters the legend bar, keeping the single clean `Identity (%)` legend focused strictly on the quantitative HSP scale. Explain the subtle grey/blue background word dots clearly inside one concise phrase in the figure caption.

## Checking coordinate precision with `map_ggchord_position()` for breakpoint notes {#annotate-check}

Whenever adding a crisp arrow or vertical reference line (`geom_vline()`) to spotlight a major rearrangement breakpoint at `20,000 bp` inside a multi-sequence matrix, confirm the exact continuous axis coordinate first via `map_ggchord_position()` or cumulative length sums rather than eyeballing pixel locations. That guarantees your callout line stays locked onto `20,000 bp` even if you later widen `x_gap` or reorder sequences!

## Avoiding misleading smoothing or jitter on exact sequence dot plots {#no-jitter}

Unlike statistical scatter plots of noisy clinical measurements where `geom_jitter()` helps break ties, every dot `(pos, pos2)` on a genomic dot plot encodes an exact discrete base pair. Adding jitter or smoothing curves fabricates fake coordinate positions and blurs true single-base repeat spacing! Use **transparency (`alpha`)**, **smaller `size`**, or **2D binning** instead whenever tackling dense regions.
