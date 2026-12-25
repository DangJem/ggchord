Classic Circos-style figures shine when quantitative measurements—GC content, sequencing read depth, conservation scores, or gene coverage—wrap smoothly right alongside the sequence backbones. In `ggchord`, quantitative tracks are completely decoupled from the coordinate system: any track declared with **`layout_track()`** or **`add_track()`** works identically on `coord_chord()` arcs, wrapping radially outward (`side = "positive"`) or inward (`side = "negative"`).

Crucially, **physical band thickness (`mm`) and numerical data range (track Y scale) stay completely separate**. Two genomes carrying the same `0..10` signal scale can always be compared directly by height, even if you adjust `thickness = 11` to give the band more breathing room on a large poster.

## Layer an area and line geometry inside one shared outer track {#area-line}

Declare a track band once with `layout_track(id, side, thickness, gap, axis_position)`, then pass `track = "signal"` to every `geom_track_*()` layer that belongs inside that band. Because both `geom_track_area()` and `geom_track_line()` target `track = "signal"`, they share the exact same radial band and the exact same `0–10` numerical Y axis:

{{example:chord-track-area-line}}

Verify two details right on the figure:

- **Physical clearance vs. data scale:** `thickness = 11` reserves an `11 mm` tall ring band sitting `3 mm` outside the backbone (`gap = 3`), while `scale_for(scale_y_continuous("Signal", limits = c(0, 10)), tracks = "signal")` maps data values `0..10` onto that band.
- **Axis attachment (`axis_position = "start"`):** The radial Y axis attaches neatly to the displayed start of the sequence arc so readers can verify peak heights (`8` on A, `7` on B) without cluttering every window.
- **Keep sequence labels outside or inside clear of the track:** Because the signal track sits on the `"positive"` (outer) side, moving `geom_seq_label()` to `side = "negative"` gives both names and quantitative curves generous room.

## Stack baseline bars outside and a discrete heatmap tile ring inside {#bar-tile}

You can combine multiple independent tracks on opposite sides of the same backbone simultaneously. Below, an outer `"gc"` track (`side = "positive"`) plots GC percentage around a `50%` midpoint using **`geom_track_bar(stat = "identity", position = "identity", baseline = 50)`**, while an inner `"class"` track (`side = "negative"`) paints a compact categorical heatmap band using **`geom_track_tile()`**:

{{example:chord-track-bar-tile}}

Pay close attention to three contract rules shown in this example:

1. **Nonzero baselines require `position = "identity"`:** Whenever `baseline` differs from `0` (like `baseline = 50` for GC%), explicitly pass `position = "identity"` and make sure the track's Y `limits` (here `c(35, 70)`) include the baseline value `50`.
2. **Scope each track's Y axis separately:** Two tracks holding completely different units—GC% (`35..70`) versus discrete tile rows (`0..1`)—must never share one Y axis. Naming `tracks = "gc"` and `tracks = "class"` inside separate `scale_for()` calls isolates both numerical domains cleanly.
3. **Use `layers = NULL, tracks = "class"` for a track-wide fill scale:** That restricts the `"Class"` colour legend strictly to the inner tile ring so it never interferes with exterior ribbons or gene layers.

`ggchord` supports the entire track geometry family around chord arcs using the same pattern: `geom_track_point()`, `geom_track_line()`, `geom_track_path()`, `geom_track_step()`, `geom_track_col()`, `geom_track_bar()`, `geom_track_area()`, `geom_track_tile()`, and `geom_track_interval()`.

## Compute binned coverage directly from raw intervals with `stat_coverage()` {#coverage}

When your starting table holds raw aligned reads, genes, or repeat intervals (`seq_id`, `start`, `end`) rather than pre-binned values, let **`stat_coverage()`** compute exact base-level coverage proportions or mean read depth across fixed windows directly from source coordinates:

{{example:chord-track-coverage}}

Mapping `y = after_stat(mean_depth)` displays average overlapping interval depth inside each `20 bp` bin (omitting `y` defaults to the covered fraction between `0` and `1`). You can also control how empty registered references behave via `empty_domain = "zero"` (default true zero), `"na"` (missing), or `"drop"`, keeping zero-observation regions scientifically transparent.

## Complete reference for chord track geometries {#track-reference}

Every `geom_track_*()` layer accepts the exact same `track = "<id>"` target declared in `layout_track()` and automatically bends along `coord_chord()` arcs. Choose the geometry that best matches your signal's sampling structure:

| Geometry | Required positional aesthetics | Best suited for |
| --- | --- | --- |
| `geom_track_point()` | `seq_id`, `pos`, `y` | Sparse numeric observations, SNP scores, motif hits |
| `geom_track_line()` | `seq_id`, `pos`, `y` | Smooth continuous profiles (GC%, sliding conservation) |
| `geom_track_path()` | `seq_id`, `pos`, `y` | Ordered measurements drawn without sorting by `pos` |
| `geom_track_step()` | `seq_id`, `pos`, `y` | Piecewise-constant bin values and segmentation levels |
| `geom_track_col()` | `seq_id`, `pos`, `y` | Magnitude bars anchored at zero (`stat = "identity"`) |
| `geom_track_bar()` | `seq_id`, `pos`, `y` | Bars relative to a custom `baseline` (requires `position = "identity"`) |
| `geom_track_area()` | `seq_id`, `pos`, `y` | Shaded density, read depth, or GC deviation bands |
| `geom_track_tile()` | `seq_id`, `pos`, `y` (e.g. `0.5`), `fill` | Compact heatmap or categorical state rings |
| `geom_track_interval()` | `seq_id`, `start`, `end`, `y` (or `ymin`/`ymax`) | Variable-width scored blocks, CNVs, or depth windows |

## How multiple tracks stack and why `scale_for()` is mandatory {#track-stacking}

When you declare two or more tracks on the same `side` of the backbone (for example `"gc"` and `"depth"` both on `side = "positive"`), `ggchord` stacks them radially outward in declaration order. Each track reserves its own **`thickness`** (physical `mm`) plus its own **`gap`** (physical `mm` away from the previous track or backbone edge).

That physical independence means each track also carries its own numeric **Y scale**. Always wrap track-specific `scale_y_continuous()` (or tile `scale_fill_*()`) inside **`scale_for(..., tracks = "<id>")`**. If you omit `scale_for()` and add a bare global `scale_y_continuous(limits = c(35, 70))`, that limit accidentally affects *every* track in the plot—crushing a `0..1` tile track or clipping a `0..200` depth profile.

### Choosing `axis_position` and `binwidth` sensibly

- **`axis_position = "start"`** (default) attaches a single local Y axis at the beginning of each sequence arc, keeping the figure clean; **`"end"`** moves it to the opposite edge; **`"both"`** shows rulers on both ends. To hide a track's Y axis completely (for example on a discrete colour ring), pass `guide = "none"` inside `scale_for(scale_y_continuous(..., guide = "none"), tracks = "<id>")`.
- **`stat_coverage(binwidth = ...)`** picks a clean default window size, but tuning `binwidth` explicitly to produce roughly `15–60` bins per displayed sequence yields crisp, readable curves: on a `50 kb` phage, `binwidth = 1000`–`5000` reveals structural blocks cleanly without turning into noisy spikes.
- **`empty_domain` transparency:** Registered genomes that contain *zero* rows in your interval table are drawn as flat `0` values under `empty_domain = "zero"` (the default), marked missing under `"na"`, or omitted under `"drop"`. Choose `"na"` whenever absence means "not assayed" rather than "measured zero."

## Choosing track data structures, missing values, and colour contrast {#track-pitfalls}

Before finalizing a multi-track chord figure, run through four practical checks that catch the vast majority of scientific plotting errors on circular rings:

1. **Preserve gaps with `NA`, never silent interpolation:** If a sequencing-depth table drops coverage over an unmapped repeat or assembly gap, leave those bins as `NA` rather than filling them with `0` unless zero coverage is truly measured. `geom_track_line()` and `geom_track_area()` break cleanly across `NA` intervals so readers can instantly distinguish missing data from flat zero signal.
2. **Keep `geom_track_bar()` baselines meaningful:** Use `baseline = 0` (via `geom_track_col()`) for non-negative quantities such as read depth or gene counts. Reserve `geom_track_bar(position = "identity", baseline = ...)` for signed deviations around a natural reference such as `50%` GC content, zero GC-skew, or log2 fold-change `0`.
3. **Avoid competing dark palettes across adjacent tracks:** Place high-saturation diverging colours on only one focal track (for example GC deviation or heatmaps) and render companion density or coverage tracks in quiet slate, teal, or warm neutral greys. That keeps the reader's eye anchored on the primary contrast without losing quantitative context.
4. **Budget radial space before shrinking fonts:** Every `layout_track()` you add claims physical millimetres outward from (or inward toward) the chord center. When stacking two outer tracks plus repelled gene labels on a `160 mm` canvas, trim each track `thickness` from `11 mm` down to `6–8 mm` and tighten `gap` to `1.5–2 mm` so the central homology ribbons still enjoy at least half the circle diameter.

### Adapting track axes when genomes span different lengths

Because each chord arc scales proportionally to molecule length while track `thickness` stays fixed in millimetres, a tiny `5 kb` plasmid displays the same radial track height as a `60 kb` phage—making vertical comparisons across sequences effortless. However, a very short arc offers far less circumferential space for dense `geom_track_col()` bars or horizontal `geom_track_tile()` blocks. In mixed-length rings, favour smooth `geom_track_line()` / `geom_track_area()` profiles or widen `binwidth` proportionally on shorter partners so every signal stays legible.

## Combine homology ribbons with a real phage CDS coverage ring {#real-multitrack}

Finally, put ribbons and quantitative tracks together on three real bacteriophage genomes (`MT108731.1`, `MT118296.1`, and `OQ646790.1`): strong BLAST homology ribbons (`identity_pct >= 85`) fill the interior circle while an outer `5,000 bp`-bin **`stat_coverage()`** track summarizes CDS density along every genome:

{{example:chord-real-multitrack}}

Notice how cleanly `scale_for()` keeps the continuous ribbon identity scale (`layers = "hits"`) completely independent from the outer coverage Y axis (`tracks = "gene_cov"`). Pushing `geom_seq_label()` out to `offset = 15` places every accession string smoothly outside the coverage ring so nothing collides. When adding a second outer track (such as GC% deviation above CDS coverage), simply add another `layout_track()` call and bump the sequence-label `offset` by the new track's `thickness + gap` so every ring layer breathes comfortably without crowding adjacent ticks or titles.
