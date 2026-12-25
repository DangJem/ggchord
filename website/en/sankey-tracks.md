Because `coord_sankey()` shares the exact same `(along, across)` track frame as `coord_collinear()` and `coord_spokes()`, any quantitative track declared with **`layout_track()`** attaches cleanly beside both mirrored banks. Whether you want GC% composition profiles, discrete state strips (`Core` / `Island` / `Mobile`), or live binned CDS coverage straight from GFF3 intervals, tracks run linearly alongside every vertical or horizontal Sankey rail in **physical millimetres (`mm`)**.

## Pair a GC% area track and a clipped tile strip on opposite flanks {#dual-tracks}

Below, a two-sequence Sankey layout places a continuous **GC% area track** (`baseline = 50`, `thickness = 5.5 mm`) on `side = "negative"` alongside a compact **categorical sequence-class tile strip** (`Core`, `Island`, `Mobile`) on `side = "positive"`:

{{example:sankey-track-area-tile}}

Inspect five crisp technical details keeping dual-flank tracks collision-free:

1. **Always budget generous vertical `layout_sequences(gap = ...)`:** Notice how our script sets `gap = 20` (`mm`). Because the mini `"GC%"` track axis (`axis_position = "start"`) sits at the `pos = 1` top end of each sequence, a smaller `gap` (such as `10–12 mm`) can trigger **`Tracks on different display rows overlap`**—raising `gap` to `18–22 mm` or trimming `thickness` resolves the check immediately.
2. **Valid `axis_position` values are `"start"`, `"end"`, or `"both"`:** `layout_track()` does **not** accept `axis_position = "none"`. To hide numeric Y ticks on a categorical tile strip (`class`), keep `axis_position = "start"` and silence the axis inside its scoped Y scale: `scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "class")`.
3. **Clip edge tiles cleanly with `bounds = "clip"`:** Passing `bounds = "clip"` to `geom_track_tile()` keeps boundary bins near `pos = 1` and `pos = L` strictly flush against the sequence ruler ends.
4. **Isolate categorical track `fill` via `layers = NULL, tracks = "class"`:** That guarantees the `Core`/`Island`/`Mobile` palette applies *solely* to the tile track and never overrides ribbons or CDS arrows.
5. **Move sequence ticks clear of `"positive"` tile strips:** In this compact illustration, default ticks sit on the `"positive"` side behind the translucent tile strip. In a final publication figure, pass `guide_seq_axis(side = "negative")` (or hide redundant ticks with `guide = "none"`) so numbers stay completely crisp beside the coloured class tiles!

## Compute live 5 kb CDS coverage on two real bacteriophages {#real-tracks}

You rarely need to pre-bin annotation densities manually in `dplyr`. `geom_track_area()` accepts raw interval columns (`start`, `end`) directly with **`stat = "coverage"`**. Below, **MT108731.1** (`64,323 bp`) and **MT118296.1** (`32,090 bp`) display live `5 kb` binned CDS coverage beside high-identity BLAST homology ribbons:

{{example:sankey-real-multitrack}}

Trace how cleanly both layers work together: passing `genes` (`seq_id`, `start`, `end`) straight into `geom_track_area(..., stat = "coverage", binwidth = 5000)` lets `ggchord` compute exact fractional base coverage inside `[0, 1]` along both mirrored columns automatically. Setting `layout_track(id = "gene_cov", side = "negative", thickness = 7, gap = 3)` keeps the steel-blue coverage profile safely along the outer left flank of each column while the yellow `Identity (%)` ribbon sweeps unobstructed across the central corridor.

## Choosing the right track geometry and `binwidth` {#track-table}

| Track geometry | Mapped columns | Key options | Best Sankey use |
| --- | --- | --- | --- |
| `geom_track_area()` | `pos + y` (or `start + end`) | `baseline`, `stat = "coverage"`, `binwidth` | GC% skew, coding density, coverage curves |
| `geom_track_bar()` | `pos + y` | `baseline`, diverging `fill` | Signed deviations around genome mean |
| `geom_track_col()` | `pos + y` | `fill`, `limits = c(0, max)` | Depth histograms, read counts, hit scores |
| `geom_track_tile()` | `pos + y`, categorical `fill` | `bounds = "clip"`, `guide = "none"` | State strips (`Core`, `Island`, `Mobile`) |

When computing `stat = "coverage"`, scale `binwidth` roughly to **`1/10` to `1/30` of typical sequence length** (`5000` for `32–64 kb` phages; `100000` for `3 Mb` bacterial chromosomes) and lock the Y scale at `limits = c(0, 1)` so curves stay fairly comparable across unequal-length genomes.

## Avoiding crowding when tracks mirror onto both columns {#track-budget}

Remember that every track added without `instance_id` filtering renders **twice** on `coord_sankey()`—once on the query column and once on the subject column! On a `160 mm` wide figure with `column_gap = 52 mm`, keeping tracks slim (`thickness = 5–7 mm`, `gap = 2.0–3.0 mm`) preserves clean breathing room on both outer margins. If you only want a quantitative profile beside the **query** column (say, read depth of the query isolate mapped onto the reference), filter the track data with `instance_id = paste0("left:", seq_id)` so the subject column stays uncluttered!

## Troubleshooting overlapping or missing Sankey tracks {#tracks-troubleshoot}

- **Error `Tracks on different display rows overlap`:** Increase `layout_sequences(gap = ...)` (e.g., `18–22 mm`) or reduce track `thickness` and `gap` inside `layout_track()`.
- **Error when passing `axis_position = "none"`:** Use `axis_position = "start"` (or `"end"`/`"both"`) and hide tick marks cleanly via `scale_for(scale_y_continuous(..., guide = "none"), tracks = "<id>")`.
- **Track tiles spill past `pos = 1` or `pos = L`:** Add `bounds = "clip"` to `geom_track_tile()`.
- **Track `fill` scale accidentally recolours ribbons or genes:** Include **`layers = NULL, tracks = "<id>"`** inside `scale_for()` to isolate the track palette cleanly.
- **Coverage curve reads flat zero:** Confirm `geom_track_area()` maps interval columns `start` and `end` (not `pos`) and that `binwidth` suits the genome scale.

## Understanding `baseline` and diverging fill on `geom_track_area()` / `bar()` {#track-baseline}

On GC% or skew profiles, setting **`baseline = 50`** anchors the shaded area or bars at `50%` instead of `0%`. That immediately separates AT-rich mobile elements (`< 50%`, dipping inward toward the backbone) from GC-rich horizontally transferred islands (`> 50%`, projecting outward away from the backbone). Without `baseline`, a narrow fluctuation between `42%` and `62%` rides high on a flat solid wall of colour and hides the very composition breaks you want readers to spot! Combine `baseline = 50` with a concise axis label (`"GC%"`, `breaks = c(40, 60)`) so readers read exact percentages effortlessly even on compact multi-sequence columns.

## Placing sequence ticks opposite outer tracks so ink never clashes {#ticks-vs-tracks}

When you attach a quantitative track on **`side = "negative"`** (the outer left flank of each vertical rail), put sequence ticks cleanly on the opposite side (`guide_seq_axis(side = "positive")`) or keep them subtle—and vice versa when attaching a categorical tile strip on **`side = "positive"`**. On a dual-track layout carrying *both* `gc` (`negative`) and `class` (`positive`) simultaneously (as in `sankey-track-area-tile`), silencing redundant interior ticks with `scale_seq_continuous(guide = "none")` or reducing `breaks` keeps both tracks crisp and effortless to scan from `pos = 1` down to `pos = L`!

## Comparing `geom_track_area()`, `bar()`, `col()`, and `tile()` honestly {#geom-track-choices}

- **Smooth continuous signals (`GC%`, `coverage`, conservation score):** `geom_track_area()` draws a continuous ribbon with crisp baseline anchoring—ideal for spotting broad regional shifts across `30–200 kb` phages.
- **Centered deviations (`GC - 50%`, fold-change log2 ratios):** `geom_track_bar()` emphasizes discrete window heights rising above and dipping below `baseline`.
- **Non-negative counts (`read depth`, `SNP count per bin`):** `geom_track_col()` starts cleanly at `0` without implying negative values are possible.
- **Discrete genomic states (`Core`, `Island`, `Mobile`, methylation flag):** `geom_track_tile()` paired with `bounds = "clip"` and `guide = "none"` on its Y axis paints clean flat strips without meaningless numeric ticks.

## Stacking two tracks cleanly on a single outer flank {#stacking-tracks}

What if you want **both** `GC%` and `CDS coverage` stacked together on the outer left flank (`side = "negative"`) so the right flank stays clear for homology ribbons? Simply declare two `layout_track()` layers sharing `side = "negative"` (`id = "gc"` first, `id = "gene_cov"` second), keeping each slim (`thickness = 4.5–5.5 mm`, `gap = 2.0–2.5 mm`). `ggchord` automatically offsets the second track outward beyond the first with zero overlap—just remember to widen `ggsave()` slightly and raise `layout_sequences(gap = 20–24)` so consecutive sequences keep clean vertical breathing room between track axes!

## Auditing track scale separation and `instance_id` filtering {#track-audit}

Before finalizing any multi-track Sankey figure, run three quick checks: confirm every track's `id` matches the exact `track = "..."` string in its corresponding `geom_track_*()` layer; verify every discrete `fill` track wraps its palette inside `scale_for(..., layers = NULL, tracks = "<id>")` so ribbon/gene fills remain untouched; and double-check whether you truly want the track mirrored on both columns—if the data describe only query-side read depth, add `instance_id = paste0("left:", seq_id)` to keep the right subject column crisp and distraction-free!

## Handling missing bins and unequal sequence lengths honestly {#missing-bins}

When plotting external GC% or RNA-seq depth tables on a mirrored Sankey view, real datasets occasionally contain **unsequenced assembly gaps (`N` runs) or zero-coverage deletions**. Keep missing values explicitly as **`NA`** rather than imputing zeros blindly inside `geom_track_area()` or `geom_track_tile()`: imputing `0` falsely signals `"zero depth"` or `"0% GC"` where data were simply unavailable! Also lock identical `limits` inside `scale_for(scale_y_continuous(..., limits = ...), tracks = ...)` across both columns so every visual peak represents the exact same quantitative magnitude on **A** and **B** alike.

## Combining quantitative tracks with `geom_seq_region()` and `geom_site()` {#track-plus-anno}

In a multi-evidence comparative figure, place translucent `geom_seq_region()` highlights *behind* the backbone first, attach quantitative `layout_track()` strips cleanly onto the `"negative"` outer flank (leaving `"positive"` clear for central ribbons), and layer key `geom_site()` markers strictly on top with `instance_id` scoping if needed. That disciplined separation keeps **every biological modality in its own dedicated physical lane**, eliminating visual clutter even when combining three distinct evidence tables on a single `160 mm` canvas!

## Verifying track axis readability on compact export canvases {#track-axis-check}

Because `axis_position = "start"` repeats each track's mini axis beside the `pos = 1` top end of every sequence, keep track axis titles crisp and terse (`"GC%"`, `"CDS cov"`, `"Depth"`—never long prose labels). On `axis = "x"` horizontal banners, rotate your mental check `90°`: mini axes stand vertically at the left end of each horizontal track strip, so check that `gap` leaves generous horizontal clearance between consecutive sequences!

Finally, verify that track axis text size harmonizes with sequence tick text size across both columns so neither secondary quantitative scale visually overpowers the primary genomic comparison flowing across the central corridor.

Taking ten extra seconds to balance track thickness against spine weight guarantees every quantitative band enhances—rather than obscures—your core synteny evidence.
