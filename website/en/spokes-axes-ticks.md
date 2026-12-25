Because every spoke in `coord_spokes()` is a self-contained ruler pointing outward along its own compass angle, **backbone shape** and **axis tick orientation** affect readability far more strongly than in horizontal `coord_collinear()` plots. A tick label style that reads cleanly at 12 o'clock can collide straight into its own backbone at 3 o'clock unless you understand the geometry of `geom_seq()`, `geom_seq_arrow()`, and `guide_seq_axis()`.

## Choose among four backbone shapes on spokes {#shapes}

`ggchord` supports multiple backbone profiles on radiating spokes—all sharing the exact same `1..L` coordinate scale. Compare **`shape = "line"`**, **`shape = "band"`**, **`shape = "double"`**, and **`geom_seq_arrow(..., marker_count = 3)`** across the identical three-sequence star:

{{example:spokes-backbone-shapes}}

Match each backbone silhouette to its concrete biological communication goal:

- **`shape = "line"` (top left):** A clean, single-stroke ruler ideal for dense multi-track plots or figures where homology ribbons and CDS arrows already carry rich colour. It leaves maximum open space on both sides of the axis.
- **`shape = "band"` (top right):** A solid physical ribbon of width `thickness` (in `mm`) supporting `fill` aesthetic mapping and a distinct border `colour`. Use `"band"` when highlighting sequence identity groups, chromosomal classes, or a focal isolate (as in `3.4.3`).
- **`shape = "double"` (bottom left):** Draws parallel twin strands representing double-stranded DNA explicitly. On `coord_spokes()`, `"double"` works beautifully when teaching strandedness on short viral or plasmid amplicons (`thickness = 2.6 mm` keeps the two parallel strokes clearly resolved).
- **`geom_seq_arrow(..., marker_count = 3)` (bottom right):** Adds repeating directional chevrons along the full length of each spoke rather than only at the outer tip. On long genomes cropped closely or heavily overlaid with ribbons, repeating markers remind readers immediately which way `1 → L` runs even when the outer arrowhead sits under a dense annotation cluster.

Notice the aesthetic difference between `"line"`/`"double"`/`geom_seq_arrow()` and `"band"`: strokes consume **`colour`**, whereas filled bands consume **`fill`** (with `colour` controlling only their outer outline). Supplying `fill = seq_id` to `shape = "line"` produces no colour change because a one-dimensional stroke has no interior polygon.

## Emphasize or silence individual spoke axes with `guide_seq_axis(sequences = ...)` {#subset}

When one query spoke (`Focal`) drives a comparison against two partner lineages (`Partner_1`, `Partner_2`), drawing equally dark tick rulers on all three sequences adds redundant visual clutter. Inside `scale_seq_continuous()`, passing **`guide_seq_axis(sequences = "Focal", side = "positive", theme = ...)`** renders ticks **only** on `Focal` while styling them with a distinct terracotta highlight so the eye locks straight onto the coordinate frame that matters:

{{example:spokes-axis-subset}}

Remember one strict validation rule enforced by `guide_seq_axis()` inside `ggchord`: **its local `theme = theme(...)` accepts only standard ggplot2 axis elements—`axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, and `axis.title`** (never `ggchord.axis.*` names). Keeping the theme limited to those five elements gives you surgical control over line colour, tick width, tick length, and bold focal labels without affecting any global plot theme or any track axis.

You can also target multiple axes simultaneously—for example, `sequences = c("Focal", "Partner_1")`—or pair two separate `guide_seq_axis()` calls when combining an emphasis guide on one spoke with quieter muted ticks on companion spokes. Even when a partner spoke's tick marks are suppressed to reduce ink, its underlying `1..L` coordinate mapping stays 100% active for ribbons, genes, and tracks.

## Compare `"horizontal"`, `"parallel"`, and `"perpendicular"` tick text {#orientation}

Because spokes point around all `360°` of the circle, tick label rotation interacts directly with spoke angle. Compare **`orientation = "horizontal"`**, **`"parallel"`**, and **`"perpendicular"`** on the same three-genome star (`48,000`, `36,000`, and `42,000 bp`):

{{example:spokes-axis-orientation}}

Read every panel at both 12 o'clock and 4/8 o'clock before picking a default:

- **`orientation = "horizontal"` (left):** Keeps every number upright on the page so readers never tilt their heads. On vertical spokes (12 o'clock), horizontal numbers read like a crisp textbook y-axis; on diagonal spokes (4 and 8 o'clock), wide comma-formatted strings like `40,000` need slightly more radial clearance so adjacent tick values stay separated.
- **`orientation = "parallel"` (middle):** Rotates numbers to run straight along the spoke tangent (auto-flipped right-side up on the left hemisphere). This compact layout packs dense tick values tightly against long diagonal rulers without spilling across neighbouring wedges—making it the natural choice when `length` reaches `50–200 kb` with frequent breaks (`spokes-intermediate` and `case-radial` both feel effortless with parallel-style reading).
- **`orientation = "perpendicular"` (right):** Stands every number straight out from the spoke normal like spokes on a bicycle wheel. It excels when tick values are short (`0`, `50`, `100`) and sparse, but wide comma-formatted numbers like `48,000` consume significant lateral width inside narrow wedges.

Whenever formatting genomic lengths above `10,000 bp`, combine `scale_seq_continuous(labels = scales::label_comma())` (or `label_number(scale = 1e-3, suffix = " kb")`) with explicit `breaks` so digits remain crisp and concise. Switching `48,000` to `48 kb` instantly cuts tick text width nearly in half at every orientation!

## Placing ticks safely opposite ribbons and tracks {#side}

Every spoke carries a local signed normal direction (`"positive"` vs. `"negative"`). On a spoke pointing straight up (`0°`), `"positive"` points left/counterclockwise and `"negative"` points right/clockwise (rotated automatically with the spoke around the hub). Inside `guide_seq_axis()`, setting **`side = "positive"`** or **`side = "negative"`** keeps tick labels firmly out of the path of an outer GC% track (`layout_track()`) or a dominant homology wedge.

Think systematically about the two sides of every spoke:

1. **Assign one side to primary ticks and the other to quantitative tracks or gene labels:** For instance, if `layout_track("gc", side = "positive")` rides outward along one flank of each spoke, place sequence ticks on `side = "negative"` so ticks never collide with the track baseline or area fill.
2. **Use `guide = "none"` cleanly on uncluttered overview diagrams:** On a pure topology diagram showing clade structure or ribbon routes (`spokes-ribbon-routes`, `spokes-hub-sizes`), suppressing coordinate ticks with `scale_seq_continuous(guide = "none")` removes needless ink—while keeping the sequence coordinate system fully intact for every ribbon endpoint.

## Summary table of backbone and axis controls {#axis-table}

| Control | Function | Key values / units | What changes visually |
| --- | --- | --- | --- |
| `shape` | `geom_seq()` | `"line"`, `"band"`, `"double"` | Silhouette of every spoke backbone |
| `thickness` | `geom_seq()` | Numeric (`mm`, scalar or named `seq_id`) | Width of `"band"` or spacing of `"double"` |
| `marker_count` | `geom_seq_arrow()` | Positive integer (e.g., `3`) | Number of repeating directional chevrons along spoke |
| `sequences` | `guide_seq_axis()` | Character vector of `seq_id` | Restricts tick rendering to selected spokes |
| `side` | `guide_seq_axis()` | `"positive"` / `"negative"` / `"auto"` | Chooses which flank carries ruler ticks |
| `orientation` | `guide_seq_axis()` | `"horizontal"`, `"parallel"`, `"perpendicular"` | Rotation of tick numbers relative to spoke angle |
| `theme` | `guide_seq_axis()` | `axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, `axis.title` | Restyles selected spoke axis locally |

## Diagnosing common backbone and tick mistakes {#axis-troubleshoot}

- **Passing `ggchord.axis.*` elements into `guide_seq_axis(theme = ...)`:** Replace them with standard ggplot2 axis names (`axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, `axis.title`). `ggchord` stops explicitly on unsupported element names inside the local guide theme.
- **Mapping `fill` on `geom_seq(shape = "line")` or `geom_seq_arrow()`:** One-dimensional line strokes respond only to `colour`. Switch to `shape = "band"` whenever you want a filled backbone polygon with a separate border stroke.
- **Tick labels colliding on long diagonal spokes:** Switch `labels` to compact kilobase formatting (`scales::label_number(scale = 1e-3, suffix = " kb")`) or change `orientation = "parallel"` so long strings hug the spoke neatly instead of jutting sideways into the wedge.
- **Arrow direction markers hidden inside dense ribbons:** Raise `marker_count = 3` (or `4`) on `geom_seq_arrow()` and draw the backbone layer *after* `geom_link_ribbon()` so the directional chevrons stay sharp on top of semi-transparent homology bands.

## Formatting genomic coordinates cleanly across mixed-size spokes {#mixed-breaks}

One of the trickiest real-world spokes challenges occurs when `MT108731.1` spans `64,323 bp` beside `MT118296.1` spanning `32,090 bp`. Under automatic pretty breaks, the longer spoke might display `0, 20000, 40000, 60000` while the shorter spoke prints `0, 10000, 20000, 30000`—readable individually, yet slightly noisy when comma-separated zeros pile up on diagonal `4` and `8` o'clock axes. Applying a shared unit formatter via `scale_seq_continuous(labels = scales::label_number(scale = 1e-3, suffix = " kb"))` shortens `40,000` immediately into `40 kb`, cutting text width roughly in half while keeping exact numeric comparability across every spoke. Remember too that `ggchord` anchors genomic coordinates as **1-based closed ascending intervals (`1..L`)**; never pass `0`-based break hacks to shift the visual origin off `pos = 1`.

## Combining dual guides cleanly for focal vs. background spokes {#dual-guides}

When presenting a one-versus-five comparison, you can combine **minimal background cues** with **high-precision focal coordinates** by calling `guide_seq_axis()` explicitly inside `scale_seq_continuous()`. Style the single focal reference axis with bolder `axis.line`, crisp `axis.ticks`, and terracotta `axis.text` (`#B54F39`) so readers verify exact coordinates directly on the query sequence, while partner spokes stay completely clean with only their outer `geom_seq_label()` accession names and backbone arrows visible. Because every spoke retains its internal linear transformation regardless of whether tick ink is drawn, hiding secondary ticks reduces ink dramatically without sacrificing a single base pair of alignment precision.

## Why backbone drawing order decides visual crispness {#draw-order}

In `ggplot2` and `ggchord`, layers render strictly bottom-to-top in the order you add them with `+`. On `coord_spokes()`, **always place `geom_seq()` or `geom_seq_arrow()` *after* `geom_link_ribbon()` and `geom_seq_region()`**, yet *before* `geom_gene()` (or immediately beside `geom_gene()` depending on whether you want gene outlines sitting on top of the backbone border). Putting `geom_seq_arrow()` *before* `geom_link_ribbon()` causes semi-transparent ribbons to glaze directly over the directional arrowhead at `pos = L`, muting the spoke colour and making orientation flips (`-1`) far harder to spot at a glance.
