Because `coord_spokes()` shares the exact same `(along, across)` track frame as `coord_collinear()`, you can attach continuous GC% curves, divergence bars, categorical tile strips, and live CDS coverage summaries right alongside every radiating spoke—while simultaneously grouping phylogenetically related lineages into distinct angular clades using **`layout_sequences(group_by = seq_groups(...), group_gap = ...)`**. Putting both tools together transforms a spokes star from a pure alignment diagram into a rich multi-omic comparison figure.

## Group spokes into clades and attach a GC% area track {#groups-area}

In older notes, `group_gap` was mistakenly attributed to `coord_spokes()`. In current `ggchord`, **`group_gap` (in degrees) strictly belongs to `layout_sequences()`**, paired with `group_by = seq_groups(...)`. Below, four spokes split cleanly into **Group 1** (`A1`, `A2`) and **Group 2** (`B1`, `B2`) with an extra `28°` clade wedge between them, gentle `curvature = 0.12`, and a `GC%` area track anchored on `side = "positive"`:

{{example:spokes-geometry-tracks}}

Trace every layer of this multi-clade track plot carefully:

1. **Clade separation lives in `layout_sequences()`:** Passing `group_by = seq_groups(by = "clade", order = c("Group 1", "Group 2"))` and `group_gap = 28` opens wider angular wedges strictly between clades while keeping intra-clade neighbours compact. Notice that `layout_sequences()` in radial mode supports **only** `inner_radius` / `curvature` (on `coord_spokes()`) and `group_gap` (on `layout_sequences()`); collinear `gap` and `segment_gap` are rejected explicitly.
2. **Every track declares a physical side, thickness, and clearance:** `layout_track("gc", side = "positive", thickness = 5.5, gap = 2.5)` reserves a `5.5 mm` wide strip offset `2.5 mm` away from each spoke backbone. Because both numbers are physical millimetres, tracks keep uniform proportion across every spoke regardless of genome length.
3. **Scoped Y axes keep tracks isolated from sequence ticks:** Wrapping `scale_y_continuous("GC%", limits = c(35, 70), breaks = c(40, 60))` inside `scale_for(..., tracks = "gc")` guarantees those GC% limits never interfere with any other track or coordinate axis.
4. **Set `inherit.aes = FALSE` on track layers:** Passing `inherit.aes = FALSE` on `geom_track_area()` avoids pulling stray default mappings from `ggchord()` into a track table that carries `pos` and `gc_pct`.

## Pair bar and categorical tile tracks on opposite spoke flanks {#bar-tile}

A single spoke often needs to summarize **two unrelated signals** side by side—for instance, a continuous **GC% deviation bar track** centered around `baseline = 50` on the `"positive"` flank, and a compact **categorical sequence-class tile strip** (`Core`, `Island`, `Mobile`) on the `"negative"` flank:

{{example:spokes-track-bar-tile}}

Inspect four subtle details that keep dual-track spokes clean and bug-free:

- **Control axis position with `"start"`, `"end"`, or `"both"`:** `layout_track(axis_position = ...)` accepts **`"start"`**, **`"end"`**, or **`"both"`**—never `"none"`. To hide numeric Y ticks on a categorical tile track (`class`), keep `axis_position = "start"` and silence the axis cleanly inside its scoped Y scale: `scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "class")`.
- **Keep tile polygons strictly inside their strip with `bounds = "clip"`:** On `geom_track_tile()`, setting `bounds = "clip"` prevents boundary bins near `pos = 1` or `pos = L` from spilling past the ends of the ruler.
- **Separate discrete `fill` palettes cleanly via `scale_for()`:** Assigning `tracks = "gc"` to the `GC > 50%` red/blue scale and `layers = NULL, tracks = "class"` to the `Core`/`Island`/`Mobile` palette ensures the two categorical legends never clash or overwrite each other.
- **Open `inner_radius` slightly for dual flanks:** Negative-side tile tracks add `gap + thickness` (`2 + 3.5 = 5.5 mm`) near the central hub; bumping `inner_radius = 0.28` keeps all three spokes' inner track origins neatly separated.

## Compute real CDS coverage tracks directly from GFF annotations {#real-tracks}

You do not need to pre-bin every genomic signal in `dplyr` before plotting. `ggchord` track geometries support `stat = "coverage"` directly on raw interval feature tables (`start`, `end`). Below, three complete bacteriophages from `genome_comparison_example` plot **5 kb binned CDS coverage** right alongside high-identity BLAST ribbons:

{{example:spokes-real-multitrack}}

Look closely at how economical that layer is: feeding `genes` (`seq_id`, `start`, `end`) straight into `geom_track_area(..., stat = "coverage", binwidth = 5000)` lets `ggchord` compute exact fractional base coverage inside `[0, 1]` per spoke bin automatically. Simultaneously, notice the subtle visual cue on **`OQ646790.1`** at the bottom: because `OQ646790.1` is flipped (`orientation = -1`), its `anchor = "end"` tip label lands at its inward arrowhead end (`pos = 57,367`), right along the spoke flank where `57,367` sits—confirming why switching reversed-spoke labels to `anchor = "start"` or lateral `anchor = "center"` keeps publication figures completely crisp!

## Choosing track geometry and `stat` on radiating spokes {#track-table}

| Geometry | Data input | Supported highlight `stat` | Best biological use |
| --- | --- | --- | --- |
| `geom_track_area()` | `pos + y` (or `start + end`) | `"identity"`, `"coverage"` | Smooth GC% skew, gene density, coverage curves |
| `geom_track_bar()` | `pos + y` | `"identity"` (with `baseline`) | Signed deviations around genome mean (`GC - 50%`) |
| `geom_track_col()` | `pos + y` | `"identity"` | Non-negative counts, read depth, score bins |
| `geom_track_tile()` | `pos + y` / categorical `fill` | `"identity"` (`bounds = "clip"`) | State strips (`Core`, `Island`, `Mobile`, methylation) |

## Checklist for clean tracks and grouped clades {#tracks-troubleshoot}

- **Error when passing `group_gap` to `coord_spokes()`:** Move `group_gap` (in degrees) into `layout_sequences()` beside `group_by = seq_groups(...)`.
- **Error when passing `axis_position = "none"` to `layout_track()`:** Use `axis_position = "start"` (or `"end"`/`"both"`) and hide ticks via `scale_for(scale_y_continuous(..., guide = "none"), tracks = "<id>")`.
- **Track tiles spill beyond `pos = 1` or `pos = L`:** Add `bounds = "clip"` to `geom_track_tile()`.
- **Dual tracks crowd the central hub:** Increase `inner_radius` to `0.28–0.34`, reduce track `gap` slightly, or switch the secondary track to the `"positive"` flank by stacking a second `layout_track()`.
- **Coverage track appears empty or flat at `0`:** Verify `geom_track_area()` maps `start` and `end` (interval columns) rather than single-point `pos`, and check that `binwidth` suits the genome scale (e.g., `5000` for `50 kb` phages, not `50`).

## Designing multi-track radial hierarchy without crowding wedges {#multitrack-budget}

Adding quantitative tracks onto a radiating spokes star eats angular space faster than adding them to flat horizontal `coord_collinear()` rows, because neighbouring spokes converge toward the hub! Follow a strict **physical millimetre budget** whenever stacking tracks around `3–5` spokes:

1. **Keep primary tracks slim (`thickness = 5–7 mm`, `gap = 2.0–3.0 mm`):** A `6 mm` GC% area or coverage strip reads crisply across a `160–200 mm` wide figure without intruding into the central homology wedge.
2. **Place quantitative tracks on the `"positive"` flank and ticks on `"negative"` (or vice versa):** Splitting tracks away from primary sequence ticks stops `60%` GC labels from tangling straight into `40,000` genomic coordinates.
3. **Never stack more than two tracks per spoke on a `>= 5` spoke star:** Beyond two slim bands per spoke, the outer tips fan awkwardly wide while the inner wedges shrink tight. Switch to `coord_collinear()` or `coord_circular()` whenever you genuinely need `4–6` parallel omic tracks aligned vertically!

## Using `seq_groups()` effectively to tell a phylogenetic story {#clade-story}

In real comparative genomics, arranging four or six genomes evenly at `90°` or `60°` implies every pair is equally distant evolutionarily. Passing **`group_by = seq_groups(by = "clade", order = c("Group 1", "Group 2"))`** paired with **`group_gap = 28`** (degrees) inside `layout_sequences()` transforms blank angle itself into meaningful hierarchy: closely related members sit compactly inside one shared sector while distinct host clades or plasmid incompatibility groups separate across clean open wedges. Keep clade gap sizes restrained (`18°–36°`): widening `group_gap` beyond `60°` on a four-spoke star squeezes intra-clade neighbours below `30°`, crowding ribbons and outer tip labels together!

## Verifying `stat = "coverage"` bins against true genome length {#coverage-bins}

When feeding raw GFF3 CDS intervals into `geom_track_area(..., stat = "coverage", binwidth = 5000)`, remember how bin width interacts with molecule size. On a `32–64 kb` bacteriophage, `binwidth = 5000` yields `7–13` clean bins—smooth enough to highlight coding-dense structural modules versus intergenic regulatory troughs. On a `5 Mb` bacterial chromosome, `5000` would produce `1,000` microscopic spikes that blur into solid ink; scale `binwidth` proportionally to roughly **`1/10` to `1/30` of the spoke length** so every peak reads effortlessly at print resolution. Finally, verify that the track's Y scale uses `limits = c(0, 1)` (fractional base coverage) rather than raw base counts so curves remain comparable across unequal-length spokes!

## Understanding track baseline and negative-value bar directions {#bar-baseline}

On `geom_track_bar()`, setting **`baseline = 50`** turns a flat GC% vector into an instant deviation story: regions richer than `50%` (such as horizontally acquired high-GC islands) grow outward away from the baseline, while AT-rich mobile elements drop inward toward the spoke backbone. Without an explicit `baseline`, bars anchor at `0` (or the scale floor), making subtle fluctuations between `42%` and `62%` look nearly uniform across the entire length of a phage! Notice also how pairing `fill = gc > 50` with a calm diverging blue–terracotta palette (`#4E8BA6` vs. `#B54F39`) conveys biological meaning twice—through **both bar direction and colour**—so readers grasp GC skew in under a second.

## Keeping track legends and sequence legends uncluttered {#track-legends}

Whenever stacking two tracks onto a single spokes star (`gc` and `class` in `spokes-track-bar-tile`), inspect whether both numeric track axes actually need printed titles (`"GC%"`, `"Class"`). On a three-spoke star, `axis_position = "start"` repeats the mini track axis at every spoke's `pos = 1` hub end. Keep axis titles short (`"GC%"`, `"CDS cov"`—never verbose sentences like `"Mean coding sequence coverage per 5 kb bin"`), and remember that you can suppress duplicate tick ink on a categorical tile strip cleanly with `scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "class")` while preserving every tile's full colour legend!
