Quantitative profiles—GC content, sequencing depth, conservation scores, or categorical genomic states—turn a qualitative plasmid diagram into a data-rich genome browser in circular form. `ggchord` provides **two complementary track syntaxes** on `coord_circular()`: compact **`add_track()`** for quick single-ring overlays, and explicit **`layout_track()`** for multi-track, dual-flank, and multi-ring layouts requiring independent `scale_for()` scopes.

## Quick single-ring overlays with `add_track()` {#add-track}

For a single quantitative ring (such as binned signal bars overlaid with a trend line), **`add_track()`** bundles multiple `geom_track_*()` layers inside one call with shared physical `thickness` (`12 mm`):

{{example:circular-gc-overlay}}

Notice how cleanly `geom_track_col()` and `geom_track_line()` share the exact same `windows` table inside `add_track()`—requiring only one global `scale_y_continuous(name = "Signal (a.u.)", limits = c(0, 8))` because there is only one track on the ring.

## Pair inside and outside tracks with `layout_track()` {#dual-tracks}

When placing **two unrelated tracks** around the same plasmid—for example, a diverging **`GC%` bar track** centered around `baseline = 50` on `side = "outside"`, plus a **categorical state tile strip** (`Core`, `Island`, `Mobile`) on `side = "inside"`—switch to explicit `layout_track()` declarations paired with `scale_for()`:

{{example:circular-track-inside-outside}}

Check four critical contracts verified directly against `R/`:

1. **Nonzero `baseline` requires `position = "identity"`:** Both `geom_track_bar()` and `geom_track_area()` enforce this check loudly whenever `baseline != 0`. Passing `position = "identity"` anchors `> 50%` GC bars outward and `< 50%` bars inward cleanly!
2. **Valid `axis_position` values are `"start"`, `"end"`, or `"both"`:** Hide numeric ticks on categorical tile strips (`cls`) via `scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "cls")`, never `axis_position = "none"`.
3. **Keep tile polygons flush with `bounds = "clip"`:** Boundary bins near `pos = 1` and `pos = L` wrap cleanly around the 12 o'clock seam without overflowing.
4. **Isolate track `fill` via `layers = NULL, tracks = "cls"`:** Keeps `GC > 50%` red/blue bars and `Core`/`Island`/`Mobile` state tiles on completely independent legends!

## Plot real sliding-window GC% on `pUC19.fna` {#real-gc}

Next, compute a genuine **200 bp sliding-window GC% curve** directly from the bundled **`pUC19.fna`** DNA sequence and render it cleanly inside the double-strand plasmid rail around `baseline = 50`:

{{example:circular-real-gc-coverage}}

Notice how cleanly `geom_track_area(..., position = "identity", baseline = 50)` curves along the inner circle of `pUC19.dna` (`2,686 bp`), immediately highlighting AT-rich versus GC-rich regions around `1,000–2,000 bp` while leaving the central hub completely open for `geom_seq_label_circle_center()`! Remember to set `scale_for(scale_y_continuous("GC%", limits = c(30, 75), breaks = c(40, 50, 65)), tracks = "gc")` so ticks read intuitively at 12 o'clock.

## Track geometry reference for circular rings {#track-table}

| Geometry | Best signal | Key options |
| --- | --- | --- |
| `geom_track_area()` | Smooth `GC%`, coverage (`stat = "coverage"`) | `position = "identity"`, `baseline`, `binwidth` |
| `geom_track_bar()` | Signed deviations (`GC - 50%`) | `position = "identity"`, `baseline`, diverging `fill` |
| `geom_track_col()` | Read depth, counts, histogram bins | `width = span`, `fill` |
| `geom_track_line()` | Trend overlays on binned bars | Combine cleanly inside `add_track()` |
| `geom_track_tile()` | Categorical genomic state strips | `bounds = "clip"`, `guide = "none"` |

## Diagnosing circular track errors {#tracks-troubleshoot}

- **Error `a nonzero baseline requires position='identity'`:** Add **`position = "identity"`** explicitly to `geom_track_bar()` or `geom_track_area()`.
- **Track tiles spill past `1 / L` at 12 o'clock:** Pass `bounds = "clip"` to `geom_track_tile()`.
- **Outer `GC%` track clips at the top canvas margin:** Reduce `coord_circular(radius = ...)` to `0.72–0.80` and add `fit = "labels", clip = "off"`.
- **Two `fill`-mapped tracks fight over one legend:** Isolate the second track explicitly with `scale_for(..., layers = NULL, tracks = "<id>")`.
- **Inner track collides with `geom_seq_label_circle_center()`:** Reduce track `thickness` (`6–10 mm`) or keep `radius >= 0.80` so the central opening stays spacious.

## Choosing sliding-window size and step for real circular GC% tracks {#window-size}

On `pUC19.fna` (`2,686 bp`), a **`200 bp` window stepping every `100 bp`** yields `25` clean smooth points—detailed enough to spot the high-GC `ori` region versus lower-GC cloning flanks without turning the curve into jagged spikes. Scale windows proportionally to molecule size so curves stay visually comparable:

| Circular molecule | Recommended window | Step size | Typical `thickness` (`mm`) |
| --- | :---: | :---: | :---: |
| `2–10 kb` plasmid | `150–300 bp` | `50–100 bp` | `8–12 mm` |
| `30–100 kb` phage / BAC | `1–2 kb` | `500 bp` | `7–10 mm` |
| `1–6 Mb` bacterial chromosome | `20–50 kb` | `10 kb` | `6–9 mm` |

Remember too: **always keep missing sequence bins (`N` gaps) explicitly as `NA`** rather than imputing `0% GC`. Replacing an unsequenced assembly gap with `0` shoots a false dramatic spike straight down to the inner hub!

## Comparing `add_track()` versus `layout_track()` honestly {#add-vs-layout}

Use **`add_track()`** exclusively when building a **fast single-ring figure containing just one quantitative ring** (like `circular-gc-overlay`), where bundling `geom_track_col()` and `geom_track_line()` together saves boilerplate lines. The moment you need **two or more tracks**, **per-ring targeting (`rings = "Outer"`)**, **independent `scale_for()` Y axes**, or **separate categorical `fill` legends**, switch straight to explicit **`layout_track()`** declarations so every track carries an unambiguous `id` and physical `side`/`gap`/`thickness`.

## Avoiding clashes between inner `GC%` axes and `1 / L` ticks {#gc-axis-clearance}

On a default clockwise circle (`start_angle = 0`), both the **`1 / L` origin seam tick** and **`layout_track(axis_position = "start")` mini Y axis** meet right at 12 o'clock! Look cleanly at `circular-real-gc-coverage`: lowering the inner track slightly (`gap = 3 mm`) and placing `"GC%"` nicely formatted with `breaks = c(40, 50, 65)` keeps `40`, `50`, and `65` completely crisp beneath the `1 / 2686` seam tick. If a crowded plasmid puts a promoter straight at 12 o'clock too, switch `guide_seq_axis(side = "positive")` (outer perimeter ticks on clockwise rings) so inner tracks and outer ticks never share the same radial corridor!

## Using `stat = "coverage"` directly on circular GFF3 intervals {#circular-coverage}

You do not need manual sliding-window loops just to show gene density around a bacterial chromosome: pass raw CDS intervals (`seq_id`, `start`, `end`) straight into **`geom_track_area(..., stat = "coverage", binwidth = 25000)`** with `scale_for(scale_y_continuous("CDS cov", limits = c(0, 1)), tracks = "cov")`. `ggchord` computes exact fractional coding coverage per bin directly while keeping your script short, readable, and fully reproducible!

## Computing GC skew `(G - C) / (G + C)` on circular bacterial chromosomes {#gc-skew}

On bacterial chromosomes and large circular phages, **cumulative GC skew** reveals the exact **origin (`oriC`) and terminus (`ter`) of replication** where leading and lagging strand bias flips sign! Compute `(G - C) / (G + C)` per sliding window right inside R (storing `NA` whenever `G + C == 0`), map it to **`geom_track_area(..., position = "identity", baseline = 0)`** on `side = "inside"`, and place a diverging two-hue **`geom_track_bar()`** showing raw `GC%` deviation around `baseline = 50` on `side = "outside"`. Putting both composition signals around one double-strand rail turns `coord_circular()` into a textbook microbial genome-atlas figure!

## Handling outer track Y-axis clearance on `ggsave()` exports {#track-margin-export}

Notice in `circular-track-inside-outside` how the **`GC%`** axis ticks (`40`, `60`) rise cleanly above the top arc right at 12 o'clock. Always budget `8–12 mm` of vertical headroom above `r = 1.0` (either by setting `coord_circular(radius = 0.78–0.82, fit = "labels", clip = "off")` or by adding subtle `plot.margin = margin(12, 12, 12, 12)` inside `theme()`) so track titles like `"GC%"` never touch your top plot heading or PDF trim edge.

## Auditing `scale_for()` `fill` isolation across dual tracks and features {#dual-track-scales}

Whenever a single ring displays **three fill-mapped layers simultaneously**—for instance, `geom_feature(id = "genes", aes(fill = type))`, `geom_track_bar(track = "gc", aes(fill = gc > 50))`, and `geom_track_tile(track = "cls", aes(fill = state))`—remember the exact `scale_for()` targeting syntax: **`layers = "genes"`** isolates the feature ring, **`layers = NULL, tracks = "gc"`** isolates the bar track, and **`layers = NULL, tracks = "cls"`** isolates the tile strip! Setting `layers = NULL` explicitly on track fill scales prevents accidental bleed onto annotation polygons or internal ribbons.

## Keeping track colour ramps colourblind-safe and print-legible {#track-palettes}

Avoid neon red-green diverging scales on `GC%` or RNA-seq fold-change tracks. Pair slate blue (`#4E8BA6`) with muted terracotta (`#B54F39`) around `baseline = 50`, keep `state` tile palettes restrained (`Core` teal, `Island` amber, `Mobile` plum), and check a quick grayscale preview to confirm high-value peaks remain clearly distinct from baseline troughs in black-and-white journal reprints.

## Handling `bounds = "error"` honestly on circular track intervals {#track-bounds}

All three core quantitative track geoms—`geom_track_area()`, `geom_track_bar()`, and `geom_track_tile()`—default to `bounds = "error"`. If a sliding-window script rounds the final bin edge slightly past `L` (for instance `end = 2687` on a `2686 bp` plasmid), ggchord immediately halts rather than silently truncating or wrapping that bin around base `1`. That strict guardrail protects you from off-by-one windowing bugs and mismatched FASTA versions. Fix the window clamping step inside your data preparation pipeline with `pmin(end, L)` instead of masking the error downstream.

## Why `geom_track_bar()` defaults to `stat = "count"` and needs `stat = "identity"` for precomputed GC% {#bar-stat-identity}

Following standard ggplot2 convention, `geom_track_bar()` defaults to `stat = "count"` so it can bin discrete intervals directly out of the box, whereas `geom_track_area()` and `geom_track_tile()` default to `stat = "identity"`. Whenever you supply precomputed sliding-window metrics such as `GC%`, GC skew, or read depth, remember to pass `stat = "identity"` explicitly to `geom_track_bar()`, and pass `position = "identity"` whenever `baseline` is nonzero (such as `baseline = 50` for GC deviation). Forgetting `stat = "identity"` produces confusing count heights instead of real nucleotide percentages.

## Controlling radial axis placement via `axis_position` and `axis_sequences` {#track-axis-position}

Both `layout_track()` and `add_track()` expose `axis_position` and `axis_sequences`, allowing you to decide exactly where numeric tick marks appear on the circular track. Placing a track Y-axis strictly at the `12` o'clock seam or inside a dedicated radial gap stops tick text from colliding with dense gene labels on the opposite side of the plasmid. When a plasmid contains very wide annotations spanning base `1`, inspect both the inner backbone ticks and the track's own radial axis together at final export size so no two numeric scales compete for the same angular corridor.

## Separating continuous heatmap ramps from discrete `geom_track_tile()` states {#tile-ramps}

A tile ring works equally well for continuous conservation scores and categorical segment labels such as `Core`, `Island`, and `Mobile`, yet the two encodings demand different scale choices. Continuous ratios should use a perceptually uniform sequential or diverging gradient with an explicit midpoint and units inside the legend title, while categorical tiles require a restrained qualitative palette limited to four or five distinguishable hues. Keep `scale_for()` scoped explicitly to the target track `id` so the tile ring's `fill` scale never silently overrides your CDS gene category legend on the backbone.

## Matching track `thickness` and `gap` to the final printed diameter {#track-thickness-mm}

Because track `thickness` and `gap` are defined in physical millimetres rather than unitless plot fractions, the same code can look airy on a `10 in` poster figure and claustrophobic inside a `3.5 in` single-column journal panel. Always decide your target export dimensions first, budget `thickness` around `4–7 mm` for primary quantitative tracks and `1.5–2.5 mm` for `gap` separators, and let `radius` shrink just enough to accommodate outer bands comfortably. Treating physical millimetres as your layout currency removes guesswork during multi-figure manuscript preparation.
