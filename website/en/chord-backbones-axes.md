Sequence backbones and coordinate axes carry the quantitative frame of every chord plot. Even when ribbons and genes look polished, a poorly chosen backbone style or crowded tick label can make exact base positions hard to verify.

`ggchord` splits backbone appearance and coordinate rulers into three clean layers: **`geom_seq()`** (and its directional shortcut **`geom_seq_arrow()`**) draws the molecule outline, **`scale_seq_continuous()`** defines the tick breaks and formatting, and **`guide_seq_axis()`** decides which sequences display axes, on which side, and at what text orientation.

## Choose backbone shapes and direction markers {#shapes}

`geom_seq()` supports three visible backbone geometries (plus `shape = "none"` when you want a registered coordinate space without drawing a bar, such as behind dense residue tiles):

- **`shape = "line"`**: a crisp single stroke controlled by **`linewidth`** (remember: `thickness` applies only to `"band"` and `"double"`, not `"line"`).
- **`shape = "band"`**: a filled ribbon bar whose physical width in millimetres is controlled by **`thickness`**.
- **`shape = "double"`**: a classic double-line rail ideal for double-stranded DNA molecules, spaced by **`thickness`**.

When you want explicit direction cues along a long sequence without turning the entire backbone into a thick polygon, **`geom_seq_arrow()`** draws a terminal arrowhead following the displayed orientation and lets you place evenly spaced chevrons or markers along the arc via **`marker_count`** (or exact relative `0..1` positions via `marker_at`).

Compare all four styles side by side:

{{example:chord-backbone-shapes}}

Use `"line"` or `geom_seq_arrow()` for dense multi-genome comparisons where interior ribbons are the hero; use `"band"` when highlighting a focal reference or colouring sequences cleanly by clade; use `"double"` when emphasizing double-stranded molecules. Because `geom_seq_arrow(marker_count = 4)` places markers at equal fractions of the arc regardless of length, readers can visually track direction even if a sequence's end arrow happens to sit near a crowded junction.

## Place axes outside, inside, or hide them cleanly {#axis-sides}

By default, `scale_seq_continuous()` draws a local coordinate ruler along the positive (outer) side of every sequence arc. Inside `guide_seq_axis()`, **`side`** accepts canonical normal directions:

- **`side = "positive"`** (outer perimeter on standard chord arcs): keeps ticks clear of crossing ribbons in the interior.
- **`side = "negative"`** (inner edge facing the circle center): frees the exterior perimeter for dense gene labels or outer quantitative tracks.
- **`guide = "none"`** on `scale_seq_continuous()`: hides all tick axes when a plot acts as a high-level overview where exact coordinates are less important than broad homology blocks.

Compare all three choices on the same two-sequence ring:

{{example:chord-axis-sides}}

When you place ticks on the `"negative"` (inner) side, check that crossing ribbons do not obscure the numbers—adding a modest `position_offset_ends()` or `gap` on the ribbon layer keeps tick text completely legible.

## Control tick text orientation and numeric formatting {#axis-orientation}

Long genomic coordinates such as `48,000` quickly collide if every tick label sits horizontally on a tightly curved arc. `scale_seq_continuous(labels = scales::label_comma())` formats large numbers with thousands separators, while `guide_seq_axis(orientation = ...)` sets how tick labels rotate relative to the local backbone:

- **`"horizontal"`**: keeps every label upright for effortless reading, best when ticks are sparse.
- **`"parallel"`**: aligns labels tangentially along the curved arc, minimizing radial protrusion so outer labels sit tighter to the backbone.
- **`"perpendicular"`**: radiates labels outward along the arc normal, maximizing packing density around crowded short arcs.

Compare all three orientations on the same `48 kb` and `36 kb` sequences:

{{example:chord-axis-orientation}}

Notice that `guide_seq_axis()` also defaults to `check.overlap = TRUE`: interior tick labels that would collide are thinned automatically while the sequence **start and end ticks remain protected** so readers never lose the true molecule boundaries. You can also control tick placement directly with `breaks`, `minor_breaks`, and `gap` (an absolute `grid::unit()` distance pushing the ruler outward from the backbone).

## Show and style a coordinate axis on only one focal sequence {#axis-subset}

Sometimes a chord diagram compares one focal genome against several shorter partners, and repeating tick rulers around every partner adds visual clutter. Pass **`sequences`** inside `guide_seq_axis()` to restrict the coordinate axis to one or more named references, and optionally supply a local **`theme`** to emphasize that ruler visually:

{{example:chord-axis-subset}}

Here only `Focal` carries the bold terracotta tick ruler (`1, 25, 50, 75, 100`), immediately drawing the reader's eye to the reference coordinate system without sacrificing the scaled lengths of `Partner_1` and `Partner_2`. Notice that the local axis `theme` touches only the selected ruler—it never alters the global plot theme or font sizes elsewhere on the page.

When working with repeated display instances (such as two windowed copies of the same genome covered in the next lesson), `sequences` also accepts `list(source = ..., instance = ...)` so you can place ticks on a single chosen copy rather than every copy sharing the same `seq_id`.

## Practical checklist for crisp axes on publication chords {#checklist}

Well-tuned coordinate rulers should be effortless to read when someone wants to verify a position, yet quiet enough that they never overpower the homology ribbons or coding arrows. Use these tested rules of thumb:

1. **Match break density to physical arc length:** Aim for roughly `4–6` major ticks per sequence arc on a `160 mm` figure. Passing a custom `breaks` vector or `scales::breaks_pretty(n = 4)` prevents tiny sequences from accumulating five overlapping digits while keeping long genomes anchored at regular landmarks.
2. **Always format large base-pair numbers:** Once coordinates exceed `10,000 bp`, add `labels = scales::label_comma()` so `48000` becomes `48,000`—or supply a lightweight formatter such as `scales::label_number(scale = 1e-3, suffix = " kb")` when every sequence spans tens or hundreds of kilobases.
3. **Never add an unwanted `"Position (bp)"` title on circular arcs:** On local chord axes, leaving `name = waiver()` (the default) cleanly omits a redundant axis title. Pass `name = "Position (aa)"` explicitly only when a non-default unit (like protein residues) needs emphasizing, and tune its clearance with `theme(ggchord.axis.text.offset = unit(2, "mm"))`.
4. **Coordinate axis side with tracks and gene labels:** Put ticks on `side = "positive"` when ribbons fill the circle interior, and flip ticks to `side = "negative"` when outer gene callouts or quantitative tracks claim the perimeter. If a sequence displays *both* outer tracks and dense inner ribbons, consider placing `guide_seq_axis(sequences = "Focal")` on just the reference genome and noting its scale once.

| Control | Function | Accepted values / units | Practical purpose |
| --- | --- | --- | --- |
| `shape` | `geom_seq()` | `"line"`, `"band"`, `"double"`, `"none"` | Chooses single stroke, solid bar, double rail, or hidden ruler |
| `linewidth` / `thickness` | `geom_seq()` | Native line width / physical `mm` | `linewidth` for `"line"`; `thickness` for `"band"` and `"double"` |
| `marker_count` / `marker_at` | `geom_seq_arrow()` | Integer count / `0..1` relative vector | Adds periodic direction cues along long curved arcs |
| `breaks`, `labels` | `scale_seq_continuous()` | Numeric vectors, functions, or named lists | Sets major tick locations and comma/kb formatting |
| `coordinates` | `scale_seq_continuous()` | `"local"` / `"source"` | Displays ruler ticks in window or original reference coordinates |
| `side` | `guide_seq_axis()` | `"positive"` / `"negative"` | Moves ticks outside or inside the chord circle |
| `orientation` | `guide_seq_axis()` | `"auto"`, `"parallel"`, `"perpendicular"`, `"horizontal"` | Controls tick text rotation along curved arcs |
| `sequences` | `guide_seq_axis()` | `seq_id` vector or `list(source, instance)` | Restricts coordinate rulers to selected focal references |
| `check.overlap` | `guide_seq_axis()` | `TRUE` (default) / `FALSE` | Thins colliding interior labels while always preserving start/end ticks |
| `gap` | `guide_seq_axis()` | Nonnegative absolute `grid::unit()` | Sets physical clearance between backbone and tick line |
| `theme` | `guide_seq_axis()` | `ggplot2::theme()` elements | Styles line, tick, and text appearance for selected rulers only |

## How backbone width, tick gap, and canvas fitting interact {#fit-interaction}

On a circular canvas, backbone graphics and coordinate rulers are rendered in **two different unit systems**: sequence arc lengths scale proportionally to the panel radius, whereas `thickness`, `linewidth`, tick length, and `guide_seq_axis(gap = ...)` stay fixed in **physical millimetres**. Understanding that separation prevents two subtle surprises when resizing a figure for a journal column:

- **Shrinking a plot makes fixed-width elements look relatively thicker:** A `3 mm` `"band"` backbone that feels delicate on a `180 mm` double-column figure occupies twice the angular share of an `90 mm` single-column panel. Drop `thickness` to `1.5–2 mm` and trim `gap` to `1–1.5 mm` when preparing compact subpanels.
- **Pair outer ticks with `coord_chord(fit = "labels")` or `clip = "off"`:** When `guide_seq_axis(side = "positive")` places horizontal `48,000` labels outside the ring, the default bounding box of the sequence arc alone can clip the outermost digits. Switching to `coord_chord(fit = "labels")` automatically measures the rendered tick and label boxes so the entire circular ruler stays comfortably inside the plot margins without manual `xlim`/`ylim` guessing.
- **Separate `"band"` edges cleanly from inner ribbons:** Ribbons anchor to the inner edge of the sequence backbone (or to a shifted radius when you apply `position_offset_ends()`). Using a dark thin stroke (`colour = "grey25"`, `linewidth = 0.25`) around a filled `"band"` keeps light clade fills visually distinct from pale ribbons that touch the same arc.

## When a ruler still looks crowded or collides {#troubleshooting}

If endpoint ticks (`1` and `L`) still kiss across the narrow white slot between two neighbouring genomes, widen `layout_sequences(gap = ...)` by `4°–8°` rather than shrinking tick fonts below readable size (`< 7 pt`). On mixed-radius rings, verify whether a tick line on an outer sequence crosses into a neighbour's label space—shifting `orientation` from `"perpendicular"` to `"parallel"` cuts radial protrusion nearly in half and immediately frees clean space around the circle.

Finally, when you explicitly switch a plot to protein or megabase coordinates, keep the displayed tick labels honest: pair `scale_seq_continuous(labels = scales::label_number(scale = 1e-6, suffix = " Mb"))` with a short caption note or explicit axis `name` so readers can instantly distinguish base pairs, kilobases, megabases, and amino acid residues.
