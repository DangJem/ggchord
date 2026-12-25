Synteny strips tell an even richer story when quantitative profiles—GC content, sequencing read depth, conservation scores, or gene coverage—ride directly above or below each straight genome row. In `ggchord`, **`layout_track()`** works identically on `coord_collinear()` and `coord_chord()`: declare each track once, attach `geom_track_*()` layers by `track = "<id>"`, and isolate every track's Y scale inside **`scale_for(..., tracks = "<id>")`**.

Crucially, **physical band height (`mm`) and numerical data range remain completely independent**: every row sharing a `0..10` track scale can be compared straight across the figure by height, regardless of molecule length or chosen `thickness`.

## Layer an area and line geometry inside one shared linear track {#area-line}

Declare `"signal"` once with `layout_track(id = "signal", side = "positive", thickness = 10, gap = 2.5, axis_position = "start")`, then bind both `geom_track_area()` and `geom_track_line()` to `track = "signal"`:

{{example:collinear-track-area-line}}

Verify two details right on the canvas:

- **`thickness = 10` (physical height) vs. `limits = c(0, 10)` (numerical range):** Peak `8` on **A** and peak `7` on **B** compare directly by exact vertical height.
- **`axis_position = "start"`:** Attaches one clean local Y axis on the left edge of each row without cluttering the interior. Note that `axis_position` accepts `"start"`, `"end"`, or `"both"`—to hide a track axis completely, pass `guide = "none"` inside `scale_for(scale_y_continuous(..., guide = "none"), tracks = "<id>")`.

## Stack baseline GC bars above and a discrete heatmap tile strip below {#bar-tile}

You can mount independent tracks on opposite sides of the exact same horizontal row simultaneously. Below, `"gc"` (`side = "positive"`, `gap = 4.5` to clear tick labels!) draws bars relative to a `50%` midpoint using **`geom_track_bar(stat = "identity", position = "identity", baseline = 50)`**, while `"class"` (`side = "negative"`) paints a compact categorical strip using **`geom_track_tile(bounds = "clip")`**:

{{example:collinear-track-bar-tile}}

Remember three essential contract rules shown here:

1. **Nonzero baselines require `position = "identity"`:** Whenever `baseline` differs from `0` (like `baseline = 50` for GC%), explicitly pass `position = "identity"` and make sure the track Y `limits` (`c(35, 70)`) enclose `50`.
2. **Boundary checking via `bounds = "clip"`:** `geom_track_tile()` defaults to `bounds = "error"` so overhanging bins never go unnoticed; passing `bounds = "clip"` trims edge tiles cleanly at `1` and `L`.
3. **Isolate both Y and fill scales with `scale_for()`:** Passing `layers = NULL, tracks = "class"` restricts the `"Class"` colour legend strictly to the lower tile strip without touching ribbons or upper GC bars.

## Compute binned coverage directly from raw intervals {#coverage}

When your starting table holds raw reads, genes, or repeat spans (`seq_id`, `start`, `end`) rather than pre-binned numbers, let **`stat_coverage()`** compute exact binned depth or covered fraction directly from source coordinates:

{{example:collinear-track-coverage}}

Mapping `y = ggplot2::after_stat(mean_depth)` displays mean overlapping interval depth inside every `20 bp` window (omitting `y` defaults to covered fraction `0..1`). Empty registered sequences report transparent `0` values under `empty_domain = "zero"` (or missing / omitted under `"na"` / `"drop"`).

## Combine homology ribbons with a real phage CDS coverage track {#real-multitrack}

Put ribbons and tracks together across three complete bacteriophages (`MT108731.1`, `MT118296.1`, `OQ646790.1`): translucent BLAST ribbons (`identity_pct >= 85`) flow between aligned rows while an outer `5,000 bp`-bin **`stat_coverage()`** track summarizes CDS density along every genome (even respecting `OQ646790.1`'s reversed orientation automatically!):

{{example:collinear-real-multitrack}}

## Complete `geom_track_*()` family reference {#track-reference}

| Geometry | Required positional aesthetics | Best linear signal |
| --- | --- | --- |
| `geom_track_point()` | `seq_id`, `pos`, `y` | Sparse scores, SNPs, motif hits |
| `geom_track_line()` | `seq_id`, `pos`, `y` | Smooth continuous profiles (GC%, conservation) |
| `geom_track_path()` | `seq_id`, `pos`, `y` | Ordered profile without sorting by `pos` |
| `geom_track_step()` | `seq_id`, `pos`, `y` | Piecewise-constant bins and CNV levels |
| `geom_track_col()` | `seq_id`, `pos`, `y` | Zero-anchored magnitude bars |
| `geom_track_bar()` | `seq_id`, `pos`, `y` | Signed bars around custom `baseline` (`position = "identity"`) |
| `geom_track_area()` | `seq_id`, `pos`, `y` | Shaded depth, density, or coverage bands |
| `geom_track_tile()` | `seq_id`, `pos`, `y` (e.g. `0.5`), `fill` | Compact heatmaps or discrete state strips |
| `geom_track_interval()` | `seq_id`, `start`, `end`, `y` (or `ymin`/`ymax`) | Variable-width scored blocks or windows |

## Handling missing values, multi-track stacking, and `binwidth` choices {#track-pitfalls}

When adding quantitative profiles across multiple aligned genomes, four deliberate choices prevent the most common scientific misreadings:

1. **Keep unmapped gaps as `NA`, never silent zeros:** If a depth or methylation table omits an assembly gap or repetitive locus, leave those bins as `NA`. Both `geom_track_line()` and `geom_track_area()` break cleanly across `NA` gaps so readers never confuse missing measurements with true zero signal.
2. **Choose `binwidth` relative to genome length:** Inside `stat_coverage(binwidth = ...)`, aim for roughly `15–60` bins per displayed row. On a `50 kb` phage, `binwidth = 1000`–`5000` shows gene-density blocks crisply without turning into spiky visual static; on a `500 bp` amplicon window, drop `binwidth` to `20–50`.
3. **Stack multiple tracks on one `side` in declaration order:** Declaring `"gc"` and then `"depth"` both on `side = "positive"` stacks `"depth"` directly above `"gc"`, reserving each track's own `thickness` and `gap` in physical millimetres. Always scope each track's Y axis via `scale_for(..., tracks = "<id>")` so a `0..1` coverage scale never crushes a `35..70%` GC axis.
4. **Match colour contrast to scientific priority:** Give saturated diverging colours only to the single primary quantitative track (such as GC% deviation around `50%` or a categorical state strip) and keep secondary coverage or depth tracks in quiet slate, teal, or muted grey so the figure reads effortlessly from across a conference room.

## Choosing between `geom_track_bar()` and `geom_track_col()` {#bar-vs-col}

- Use **`geom_track_col()`** (zero baseline) for strictly non-negative measurements such as sequencing depth, read counts, or covered fraction (`0..1`).
- Use **`geom_track_bar(stat = "identity", position = "identity", baseline = ...)`** whenever your values oscillate above and below a natural reference threshold—such as `50%` GC content, zero GC-skew, or log2 fold-change `0`. Make sure `scale_y_continuous(limits = ...)` encloses the `baseline` value itself so bars anchor cleanly in both directions.

## Budget row `gap` honestly when stacking tracks {#track-budget}

Every `layout_track()` claims `thickness + gap` physical millimetres vertically away from its row. Whenever a sequence carries an upper `10 mm` GC track *and* another row beneath it connects via homology ribbons, add both heights into `layout_sequences(gap = ...)` (for example `gap = 24`–`30 mm`) so neighbouring rows never collide with tracks or Y-axis titles. When preparing a compact `120 mm` tall journal panel containing four genomes plus tracks, trim `thickness` down to `6–7 mm` and tighten `gap` to `1.5–2 mm` so homology ribbons retain generous visual prominence.

## Checking track orientation, window alignment, and Y-axis readability {#track-qa}

When a linear row is reversed with `layout_sequences(orientation = -1)` or cropped with `windows`, `ggchord` projects every attached track automatically in lockstep with the backbone—meaning a GC spike at `42,000 bp` stays strictly aligned above its exact `42,000` tick mark and gene arrow without manual coordinate flipping. That guarantee is why multi-track synteny plots remain scientifically trustworthy even after heavy layout tuning.

Before finalizing a figure with two or more tracks, verify three quick details on the rendered PDF:

1. **Check every `axis_position` for tick collisions:** If `"start"` Y-axis ticks bump into left-margin `geom_seq_label()` text, nudge accession names outward via `offset_along = -8` or switch the track axis to `axis_position = "end"` on the right edge.
2. **Confirm `stat_coverage()` `empty_domain` honesty:** When comparing a well-annotated genome beside an unannotated contig, pass `empty_domain = "na"` if missing rows mean "not yet annotated" rather than "genuinely zero coding density."
3. **Keep `limits` identical across comparable tracks:** Never allow `geom_track_area()` to auto-scale separately per genome if readers will compare peak heights directly by eye—always specify explicit `limits = c(0, ...)` inside `scale_for(..., tracks = "<id>")`.

## Preparing clean external signal tables for linear tracks {#track-inputs}

`ggchord` intentionally keeps file parsing outside `geom_track_*()` layers. When plotting real GC%, depth, or conservation tracks from bioinformatics workflows, read bedGraph or bigWig profiles upstream with `read_bedgraph()` / `read_bigwig()` (or compute sliding windows directly in R with `dplyr`), ensure every interval stays inside `1..L` (or explicitly pass `bounds = "clip"` on `geom_track_tile()`), and preserve original `seq_id` version suffixes verbatim. Because every track layer binds strictly by `seq_id` and `track = "<id>"`, you never need to interpolate different genomes onto a shared dummy grid before plotting.

### Pairing `geom_track_area()` with a reference mean line

When plotting GC content or read depth across multiple strains, adding a quiet horizontal reference line or baseline bar (`baseline = 50` for GC%) gives readers an immediate visual anchor—making AT-rich pathogenicity islands (`< 45%`) and GC-rich horizontally transferred insertions (`> 60%`) leap off the page even inside compact supplementary panels. Combining smooth profiles with discrete `geom_track_tile()` state bands ties sequence synteny, gene function, and compositional bias together on one unified coordinate frame. Always export final multi-track figures to vector PDF so fine tick lines stay razor-sharp.
