On a circular plasmid or chromosome, the **backbone silhouette** and **tick orientation** establish instant visual discipline before readers read a single gene name. A thick double-stranded rail communicates circular plasmid DNA immediately; an outer tick axis leaves the interior free for priority gene lanes; and compact `kb` tick formatting prevents long comma-separated strings from crowding around `360°`.

## Compare four circular backbone profiles {#shapes}

`ggchord` renders all four standard backbone profiles seamlessly around closed rings while keeping `1..L` base positions identical. Compare **`shape = "line"`**, **`shape = "band"`**, **`shape = "double"`**, and **`geom_seq_arrow(..., marker_count = 4)`** side by side:

{{example:circular-backbone-shapes}}

Match each silhouette to its biological purpose:

- **`shape = "line"` (top left):** A slim, minimal stroke ideal for concentric multi-ring diagrams (`3.6.9`) or dense multi-track microbial chromosomes where the ring carries rich exterior and interior layers.
- **`shape = "band"` (top right):** A solid physical collar of width `thickness` (`mm`) accepting `fill` mapping and an independent border `colour`—great for encoding plasmid replicon type or chromosome identity directly on the ring body.
- **`shape = "double"` (bottom left):** Draws parallel twin strands representing classic circular duplex DNA (`thickness = 2.4–2.8 mm` keeps both strokes clearly resolved even in compact PDF thumbnails).
- **`geom_seq_arrow(..., marker_count = 4)` (bottom right):** Stamps four repeating directional chevrons evenly around the circle—invaluable when teaching replication direction (`ori → ter`) or reminding readers which way clockwise ticks advance!

Notice the strict aesthetic contract: **one-dimensional strokes (`"line"`, `"double"`, `geom_seq_arrow()`) consume `colour`, whereas filled polygons (`"band"`) consume `fill`**. Mapping `fill` onto `shape = "line"` produces no colour change.

## Switch circular ticks between `"positive"` and `"negative"` sides {#sides}

Earlier in `coord_circular()` scripts, users occasionally guessed `"outside"` or `"inside"` for `guide_seq_axis(side = ...)`. Verified directly against `R/`, **`guide_seq_axis(side = ...)` accepts strictly `"positive"` or `"negative"`** (the signed local normal relative to the clockwise ring). Compare both flanks on a `4,800 bp` double-strand plasmid:

{{example:circular-axis-sides}}

Read both panels directly to lock in the sign convention on a default clockwise circle:

- **Left (`side = "positive"`):** Places tick strokes and labels **outside** the ring perimeter—ideal whenever the ring interior holds dense overlapping CDS arrows, promoters, or GC% area curves.
- **Right (`side = "negative"`):** Places tick strokes and labels **inside** the ring perimeter—ideal whenever the ring exterior holds perimeter elbow labels, primers, or outward quantitative tracks!

Remember that flipping `direction = "counterclockwise"` reverses the ring tangent and therefore swaps which physical side (`in` vs. `out`) corresponds to `"positive"` and `"negative"`. Always check a rendered preview whenever changing `direction`.

## Compare `"horizontal"`, `"parallel"`, and `"perpendicular"` tick labels {#orientation}

Compare all three tick rotation modes on a `6 kb` ring formatted in kilobases (`scales::label_number(scale = 1e-3, suffix = " kb")`):

{{example:circular-axis-orientation}}

Select the rotation mode matching your figure density:

1. **`"horizontal"` (left):** Keeps every label upright (`1.5 kb`, `3 kb`, `4.5 kb`) so readers never tilt their heads—the natural choice for sparse plasmid ticks (`4–6` major breaks).
2. **`"parallel"` (middle):** Curves every number tangentially along the circle (auto-flipped right-side up along the bottom hemisphere). Packs tightly against the ring perimeter without invading either inner lanes or outer callouts—ideal for dense `8–16` tick microbial chromosomes!
3. **`"perpendicular"` (right):** Stands every label radially outward/inward like clock spokes. Clear when values are short (`1`, `2`, `3`), though longer strings like `4.5 kb` extend farther radially.

## Summary table of circular backbone and axis controls {#axis-table}

| Control | Function | Valid values / units | Visual effect |
| --- | --- | --- | --- |
| `shape` | `geom_seq()` | `"line"`, `"band"`, `"double"` | Sets backbone silhouette around `360°` |
| `thickness` | `geom_seq()` | Numeric (`mm`) | Band width or twin-strand spacing |
| `marker_count` | `geom_seq_arrow()` | Positive integer (e.g., `4`) | Repeating directional chevrons on ring |
| `side` | `guide_seq_axis()` | `"positive"` / `"negative"` | Selects outer vs. inner ring flank |
| `orientation` | `guide_seq_axis()` | `"horizontal"`, `"parallel"`, `"perpendicular"` | Rotates tick labels relative to tangent |
| `theme` | `guide_seq_axis()` | `axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, `axis.title` | Restyles ring axis locally |

## Formatting clean `kb` / `Mb` ticks and origin closure {#breaks-tips}

On plasmids (`2–15 kb`), formatting with `scales::label_comma()` and `4–6` evenly spaced breaks (`c(1, 1000, 2000, ...)`) shows exact base coordinates clearly. On bacterial chromosomes (`1–6 Mb`), switch to `scales::label_number(scale = 1e-6, suffix = " Mb")` so labels stay short and never collide across the bottom arc. Notice too how `ggchord` renders the seam tick neatly as **`1 / L`** (e.g., `1 / 2686` on `pUC19`) so readers confirm both the start base and total closed plasmid length right at 12 o'clock!

## Diagnosing common backbone and tick errors {#axis-troubleshoot}

- **Error `side must be one of positive, negative`:** Replace `"outside"`/`"inside"` inside `guide_seq_axis()` with **`"positive"`** or **`"negative"`**.
- **Unsupported element inside `guide_seq_axis(theme = ...)`:** Use only standard ggplot2 elements (`axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, `axis.title`), never `ggchord.axis.*`.
- **Double-strand lines blur together into one thick stroke:** Raise `thickness` on `geom_seq(shape = "double")` to **`2.4–2.8 mm`** for thumbnails or `1.4–1.8 mm` for full-page `8–10 in` vector maps.
- **Ticks cover inner gene arrows:** Switch `guide_seq_axis(side = "positive")` (outer side on clockwise rings) or lower `clearance` carefully inside `position_lanes()`.
- **Origin tick `1 / L` collides with a 12 o'clock promoter label:** Nudge `start_angle` slightly (`-10°` to `15°`) or pass `breaks` omitting redundant interior ticks right beside `1`.

## Using `shape = "double"` with concentric inner lanes and outer ticks {#double-lane-harmony}

Classic molecular biology journals favour **twin-strand circular rails** (`geom_seq(shape = "double", thickness = 1.4–1.6)`). When stacking inner gene arrows and outer ticks around a double-strand backbone, verify two subtle clearances: set `position_lanes(clearance = 2.0)` so the innermost curved arrow leaves crisp white air inside the lower DNA strand, and use `guide_seq_axis(side = "positive")` (outer side on clockwise rings) or subtle short ticks so tick stems sprout flush from the *outer* strand without piercing across the white double-strand lumen!

## Tuning tick frequency cleanly from `1 kb` amplicons to `5 Mb` chromosomes {#tick-density}

Too many ticks crowd the perimeter like a cluttered wristwatch; too few make locating a gene coordinate slow. Use this practical break schedule matched to true molecule size:

| Molecule length | Recommended breaks | Clean formatter | Typical orientation |
| --- | :---: | --- | --- |
| `<= 1.5 kb` (amplicon / synthetic mini-circle) | Every `200–250 bp` | `scales::label_comma()` | `"horizontal"` |
| `2–15 kb` (cloning & expression plasmids) | `4–8` major breaks (`500`–`2000 bp`) | `label_comma()` or `" kb"` | `"horizontal"` / `"parallel"` |
| `20–150 kb` (large phages, BACs, plastids) | `6–10` major breaks (`5–20 kb`) | `label_number(scale = 1e-3, suffix = " kb")` | `"parallel"` |
| `1–6 Mb` (bacterial chromosomes) | `6–12` major breaks (`0.5–1 Mb`) | `label_number(scale = 1e-6, suffix = " Mb")` | `"parallel"` |

## Why `geom_seq_arrow()` beats static rings for replication tutorials {#replication-cues}

When teaching bidirectional bacterial chromosome replication (`oriC → ter`) or rolling-circle plasmid propagation, adding **`geom_seq_arrow(marker_count = 4, colour = "#B54F39")`** reinforces sequence polarity every `90°` around the ring. Students instantly recognize clockwise coordinate increase without hunting back to 12 o'clock for `1 / L`!

## Checking axis styling on dark slide decks {#dark-ring-axes}

When switching to `theme_ggchord_dark()` for a conference talk, dark-grey tick lines vanish silently against charcoal backgrounds. Restyle ticks surgically via `guide_seq_axis(theme = theme(axis.line = element_line(colour = "grey75"), axis.ticks = element_line(colour = "grey75"), axis.text = element_text(colour = "grey85")))`, keeping global plot elements completely clean. Remember that **`guide_seq_axis(theme = ...)` accepts strictly those five standard ggplot2 axis elements** (`axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, `axis.title`)—never `ggchord.axis.*`.

## Combining `"band"` backbones cleanly with inner CDS arrows {#band-plus-cds}

When encoding replicon identity directly on the circular ring via **`geom_seq(shape = "band", thickness = 3.2, colour = "grey25")`** alongside `geom_feature()` arrows inside, keep two visual guardrails in mind: increase `position_lanes(clearance = 2.6)` so inner arrows clear the wider `3.2 mm` collar cleanly, and keep band fill muted (`alpha = 0.85` or soft slate/teal tones) so bright promoter and antibiotic-resistance arrows inside remain the unmistakable focal layer! Remember also that if both `geom_seq()` and `geom_feature()` map `fill`, wrap each scale inside `scale_for(..., layers = ...)` so the two discrete legends never clash.

## Verifying tick labels near `3`, `6`, and `9` o'clock {#compass-ticks}

On circular maps with `orientation = "horizontal"`, **3 o'clock and 9 o'clock ticks** protrude farthest sideways into perimeter callouts, while **12 o'clock and 6 o'clock ticks** stay compact horizontally. When a crowded plasmid places enzyme names straight left and right, switching `guide_seq_axis(orientation = "parallel")` pulls those 3 and 9 o'clock numbers snugly flush against the DNA rail, instantly liberating several millimetres of crisp outer callout clearance on both sides!

## Auditing seam tick formatting across unequal plasmids {#seam-format}

Remember that at 12 o'clock, `ggchord` renders the closed seam cleanly as **`1 / L`** (for example, `1 / 2686` on `pUC19` or `1 / 5420` on `pETDuet-1`). On very wide bacterial chromosomes (`4,641,652 bp`), switching `labels = scales::label_number(scale = 1e-6, suffix = " Mb")` keeps the seam concise and prevents wide comma-formatted strings from pushing into nearby `oriC` labels. Always inspect the rendered seam tick directly after changing `labels` or `direction`!

## How `guide_seq_axis()` resolves `check.overlap` and `gap` around curved seams {#seam-overlap}

On circular plasmids, the coordinate seam where coordinate `L` meets coordinate `1` places the highest and lowest numeric ticks almost on top of each other. `guide_seq_axis()` enables `check.overlap = TRUE` by default specifically so colliding tick labels suppress one duplicate cleanly instead of fusing into an unreadable smudge. If your audience expects both `1` and the total plasmid length explicitly documented, increase `gap` slightly to push tick labels away from the backbone rail, or place a single concise title in the ring center while letting the seam keep one clean boundary label. Avoid turning `check.overlap = FALSE` on small plasmids unless you have already widened the tick step and inspected the final exported vector file.

## Balancing `theme_ggchord_plasmid()` and custom `guide_seq_axis(theme = ...)` {#axis-theme-layering}

Keep visual hierarchy disciplined by letting global plot styling define font family and background, while reserving `guide_seq_axis(theme = theme(...))` for the narrow set of axis elements that truly belong to the circular rail: `axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, and `axis.title`. Passing unrelated panel or legend elements inside the axis theme is ignored or rejected, which protects ring axes from drifting out of sync with the figure frame. Use a muted grey stroke for the rail ticks and slightly darker ink for tick text so thin radial ticks guide the eye without competing against coloured CDS arrows.

## Validating `orientation = "parallel"` on compact bacterial plasmids {#parallel-validation}

Tangential (`"parallel"`) tick text follows the circular arc smoothly, which reduces radial footprint on narrow multi-ring layouts and tight inset figures. However, the bottom half of the circle flips reading angle automatically so numbers never appear upside down to the reader. Whenever you switch from `"horizontal"` to `"parallel"` on plasmids shorter than `5 kb`, inspect the labels flanking `3` and `9` o'clock carefully: long comma-formatted numbers like `12,500 bp` can hug the backbone if `gap` is left at zero, whereas brief `kb` breaks or a small `gap` bump immediately restore crisp visual breathing room.
