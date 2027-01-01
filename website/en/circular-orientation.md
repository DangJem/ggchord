Even on a single closed ring, visual storytelling improves sharply when you control **where base `1` sits (`start_angle`)**, **which way coordinates run (`direction`)**, and **how much perimeter margin surrounds the circle (`radius`)**. Because every plasmid database follows slightly different conventions—some place the origin of replication at 12 o'clock, others rotate the multiple cloning site to 3 o'clock—mastering these three `coord_circular()` controls lets you align maps identically with reference publications without mutating a single base pair.

## Rotate base `1` and switch rotational direction {#angles}

`start_angle` uses the exact same compass definition shared across all polar `ggchord` coordinates (`coord_chord()`, `coord_circular()`, `coord_spokes()`): **degrees measured counterclockwise from 12 o'clock** (`0` = top, `90` = 9 o'clock, `-90` = 3 o'clock). Compare default `start_angle = 0` (`"clockwise"`), quarter-turn rotation `start_angle = 90` (`"clockwise"`), and reversed progression `direction = "counterclockwise"` side by side:

{{example:circular-start-direction}}

Trace the green plus-strand gene (`5–32 bp`) and blue minus-strand gene (`38–68 bp`) across all three panels:

- **Left (`start_angle = 0`, `direction = "clockwise"`):** Base `1` anchors straight up at 12 o'clock, ticks step clockwise (`25` at 3 o'clock, `50` at 6 o'clock, `75` at 9 o'clock), and the green `+` arrow points clockwise from `5` to `32`.
- **Middle (`start_angle = 90`, `direction = "clockwise"`):** Base `1` rotates `90°` counterclockwise to 9 o'clock while keeping clockwise progression—moving `25` straight up to 12 o'clock and the green `+` arrow cleanly across the top quadrant!
- **Right (`start_angle = 0`, `direction = "counterclockwise"`):** Base `1` stays at 12 o'clock, ticks flip counterclockwise (`25` at 9 o'clock, `75` at 3 o'clock), and the green `+` arrow sweeps *counterclockwise* from `5` to `32`—still staying 100% biologically accurate to its `+` strand!

Notice one critical scientific invariant: **reversing `direction` never alters source coordinates or gene polarity.** A `+`-strand gene always points toward *increasing* coordinates (`start → end`), so flipping `direction` flips both tick order and arrow sweep in exact lockstep.

## Balance ring radius against perimeter callouts with `radius` {#radius}

On a circular plasmid carrying dense horizontal elbow labels outside the ring, pushing the circle all the way to the panel border (`radius = 0.98`) squeezes callouts tightly against margins, while shrinking it too aggressively (`radius = 0.55`) leaves the plasmid feeling tiny inside a vast sea of whitespace. Compare **`radius = 0.55`**, **`0.78`**, and **`0.98`** side by side:

{{example:circular-radius-sweep}}

Read the exact trade-off visible across all three panels:

1. **`radius = 0.55` (left):** Ideal only when surrounding the plasmid with **two to three stacked outer quantitative tracks (`layout_track(side = "outside")`)** or **long multi-line enzyme descriptions** on both hemispheres—otherwise the ring itself feels under-scaled.
2. **`radius = 0.78` (middle):** The reliable sweet spot for **most single-ring plasmid maps** carrying perimeter elbow labels, primers, or one slim outer GC% track—both the circular vector and its outward names read effortlessly with calm margin balance.
3. **`radius = 0.98` (right):** Maximizes ring circumference when **labels sit strictly *inside* the ring** (`region = "inside"`) or when exporting a clean minimal schematic with zero external callouts (`puc-backbone`).

Remember too that `coord_circular(radius = ...)` accepts **a single numeric scalar in `(0, 1]`** (for concentric multi-ring series where each ring gets its own radius, declare `layout_ring(id = ..., radius = ...)` instead—covered in `3.6.9`).

## Practical alignment recipes for real laboratory plasmids {#recipes}

Use this concise reference table whenever matching a new plot to an existing journal or vector-editor figure:

| Desired landmark placement | `start_angle` | `direction` | Typical `radius` |
| --- | :---: | :---: | :---: |
| Base `1` at 12 o'clock (standard `ggchord` default) | `0` | `"clockwise"` | `0.80–0.86` |
| Put MCS around `396–450 bp` near 3 o'clock for easy horizontal callout | `-40` to `-20` | `"clockwise"` | `0.78–0.84` |
| Align a circular plasmid beside a counterclockwise published map | `0` | `"counterclockwise"` | `0.80–0.86` |
| Reserve broad outer perimeter for stacked GC% + coverage tracks | `0` | `"clockwise"` | `0.62–0.72` |
| Maximize inner space for dense interior annotations (`layout_annotations()`) | `0` | `"clockwise"` | `0.90–0.96` |

## Comparing `start_angle` conventions across all polar views {#polar-compare}

If you routinely draw **chord rings**, **spokes stars**, and **circular plasmids** for the exact same manuscript, keep one table firmly memorized so every figure aligns cleanly:

- **`coord_circular()`:** `start_angle = 0` (12 o'clock), **`direction = "clockwise"`** default.
- **`coord_spokes()`:** `start_angle = 0` (12 o'clock), **`direction = "clockwise"`** default.
- **`coord_chord()`:** `start_angle = 0` (12 o'clock), **`direction = "counterclockwise"`** default!

Every single polar coordinate in `ggchord` shares the exact same `start_angle` zero-point (12 o'clock) and counterclockwise positive angle convention (`+90°` = 9 o'clock, `-90°` = 3 o'clock). Only `coord_chord()` differs in default progression direction.

## Controlling aspect ratio and margins with `fit` and `theme_ggchord_plasmid()` {#fit-theme}

Never drop `coord_fixed()` on top of `coord_circular()`—`coord_circular()` already enforces a **1:1 physical circular aspect ratio** internally! Pair `coord_circular(radius = 0.80, fit = "labels", clip = "off")` with `theme_ggchord_plasmid()`, and keep `ggsave(..., width = 8, height = 8)` close to square (or slightly wider, e.g., `9 × 8 in`, when long horizontal elbow labels extend generously past 3 and 9 o'clock). If an outer ring carries a bottom legend strip, allow roughly `0.6–1.0 in` of extra height so the legend rests calmly beneath the lower labels without nudging the plasmid upward.

## Troubleshooting rotated or off-scale plasmid rings {#orientation-troubleshoot}

- **Rotating `start_angle = 90` moves base `1` to *9 o'clock* instead of *3 o'clock*:** `start_angle` counts **counterclockwise** from 12 o'clock. Pass `start_angle = -90` (or `270`) to place base `1` at 3 o'clock.
- **Outer elbow labels get sliced off despite `radius = 0.75`:** Add `fit = "labels", clip = "off"` inside `coord_circular()` and export slightly wider than tall (`width = 9, height = 8`).
- **Ring shrinks unexpectedly tiny after adding a single long label:** Check whether one verbose annotation string forces `fit = "labels"` to expand horizontal margins dramatically; wrap long names with `strwrap()` or `fit = "wrap"` inside `label_layout_repel()`.
- **Attempting to pass `radius = c(1.0, 0.6)` directly into `coord_circular()`:** Multi-ring radii belong inside separate `layout_ring(id = ..., radius = ...)` calls (covered in `3.6.9`), not as a vector inside `coord_circular()`.

## Choosing the right `start_angle` for dual-panel plasmid figures {#dual-panel-angle}

When comparing a **parental plasmid** (panel A) beside its **engineered derivative** (panel B) in a single manuscript figure, resist rotating each vector independently just to dodge a stray label! Locking the **exact same `start_angle` and `direction`** across both panels keeps `ori`, `AmpR`, and the cloning site parked at identical clock positions so readers spot inserted genes, deletions, or cassette inversions effortlessly by glancing left-to-right. If one panel carries a crowded 3 o'clock cloning cluster, rotate *both* plasmids together by `-20°` or `-30°` so their comparative coordinate frame stays perfectly synchronized.

## Avoiding silent distortion when embedding rings inside wide slides {#slide-embed}

Many presentation decks use `16:9` aspect ratios (`13.3 × 7.5 in`). Because `coord_circular()` enforces a **strict 1:1 physical circle**, the plasmid ring automatically scales down to fit the shorter height dimension (`7.5 in`), leaving generous horizontal wings on the left and right! Instead of fighting that whitespace, **put it to work**: place horizontal `geom_feature_label()` callouts outward on both hemispheres, or tuck a crisp legend vertically along the right side (`theme(legend.position = "right")`) so the plasmid ring achieves maximum crisp diameter inside the slide!

## Checking how `radius` interacts with outer label wrapping {#radius-wrap}

Remember the direct tug-of-war between `coord_circular(radius = ...)` and `label_layout_repel(fit = "wrap")`: **wider single-line labels force `fit = "labels"` to leave larger side margins**, reducing the visible circle diameter proportionally. Wrapping verbose enzyme descriptions (`wrap = 20–24`, `max_lines = 2–3`) lets you keep a bold, generous plasmid ring (`radius = 0.80–0.86`) even when annotating complex mammalian expression vectors with `20+` elements!

## Common pitfalls when aligning commercial plasmid exports {#commercial-align}

- **Commercial software draws `ori` at 6 o'clock while `ggchord` starts base `1` at 12 o'clock:** Measure the base coordinate sitting at 12 o'clock in the reference image and rotate `start_angle` explicitly (`-(pos / L) * 360` for clockwise progression) so both maps match identically.
- **Forgetting that `direction = "counterclockwise"` also flips arrow direction:** That reversal is scientifically correct—never overwrite `strand` values inside your data frame to counteract a coordinate rotation.
- **Setting `radius` slightly above `1.0`:** `coord_circular()` restricts `radius` to `(0, 1]`; reserve `fit = "labels", clip = "off"` rather than exceeding `1.0` when chasing a larger visual ring.

## Preserving consistent compass cues across multi-plasmid supplements {#supplement-consistency}

Supplementary figures in molecular-cloning papers often present six to ten derivative constructs across two stacked rows. Locking **`start_angle = 0`**, **`direction = "clockwise"`**, **`radius = 0.80`**, and identical feature-type colours across *every* plasmid in the series gives reviewers instant visual continuity—they can flip through all ten constructs like a clean flipbook and spot every single point substitution, tag insertion, or terminator swap within seconds.

## Checking `start_angle` with origin-spanning annotations {#origin-rotation}

Whenever a plasmid carries a promoter or resistance cassette wrapping across `L → 1` (using `segments` as covered in `3.6.4`), rotating `start_angle = -30` or `45` shifts the `L → 1` seam cleanly away from the 12 o'clock title or `GC%` mini Y axis while keeping the wrapped promoter seamlessly closed! Remember never to manually shift feature coordinates in your data frame just to move the seam—always rotate solely through `coord_circular(start_angle = ...)` so every coordinate still matches GenBank verbatim.

## Reconciling `start_angle` with `clip` and outer label budgets {#clip-and-angles}

When rotating a dense plasmid with `start_angle`, a long outer label that once sat neatly at the left or right horizon may swing toward the top or bottom edge where vertical panel padding is tighter. Because `coord_circular()` defaults to `clip = "on"`, labels that cross the panel boundary are silently clipped unless you either reserve headroom with a slightly smaller `radius` or expand your target canvas via `ggsave()`. Check the rotated layout directly at its final print dimensions rather than judging from a resized preview pane; a `15°` adjustment in `start_angle` often pulls a tall terminator or promoter name back onto the broad horizontal margin where wrapping stays single-line and leader elbows remain crisp.

## Checking clockwise versus counterclockwise reading order in methods figures {#direction-methods}

Switching `direction = "counterclockwise"` does more than mirror gene arrows: it reverses the sweep of every coordinate axis, every interval boundary, and every track bin along the ring so that base coordinates still increase monotonically in the chosen direction. In collaborative manuscripts, teams sometimes inherit legacy diagrams drawn in the opposite orientation; whenever you switch `direction`, explicitly state the origin anchor and sweep direction in the figure caption and verify that asymmetric features—such as split origins spanning `L` to `1`—still progress cleanly across the seam without visual inversion.
