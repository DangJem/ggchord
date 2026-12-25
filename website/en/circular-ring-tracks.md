Multi-ring plasmid evolution figures come alive when **each ring carries only the evidence that belongs on it**: a `GC%` composition track hovering strictly around the *outer* plasmid, a read-depth profile tucked cleanly along the *inner* plasmid, and **two-sided functional cassettes** on the *middle* plasmid facing directly toward the partner ring they match! Combining `layout_track(..., rings = ...)`, `scale_for(..., tracks = ...)`, and `position_offset_ends()` unlocks that exact editorial clarity.

## Attach distinct quantitative tracks to separate rings {#ring-tracks}

Passing **`rings = "Outer"`** or **`rings = "Inner"`** inside `layout_track()` pins each track exclusively to one concentric ring—preventing irrelevant empty axes from repeating across every ring. Below, `Outer` carries a blue **`GC%` area track** (`baseline = 50`, `position = "identity"`) while `Inner` carries an amber **`Depth` column track** (`0..35`), each with its own independent Y axis at 12 o'clock:

{{example:circular-ring-scoped-tracks}}

Verify two subtle rules that make this figure compile cleanly on the first try:

1. **Declare `layout_sequences(order = c("Outer", "Inner"))` explicitly:** Alphabetical default sorting would place `"Inner"` on the outside (`r = 1.0`), colliding immediately against the track clearance check!
2. **Pair `baseline = 50` with `position = "identity"` on `geom_track_area()`:** Any nonzero baseline requires explicit identity positioning so areas grow outward above `50%` and dip inward below `50%`.

Because `sig` and `dep` live inside separate `layout_track()` scopes, `scale_for(scale_y_continuous("GC%", limits = c(35, 70)), tracks = "sig")` and `scale_for(scale_y_continuous("Depth", limits = c(0, 35)), tracks = "dep")` never touch each other—even though one spans `35–70` and the other spans `0–35`!

## Place two-sided cassettes and breathing ribbon gaps on a middle ring {#two-sided}

In a three-ring series (`Outer`, `Middle`, `Inner`), the **middle ring** participates in *both* neighbouring corridors simultaneously! Stacking both `lacZ` (shared with `Inner`) and `f1 ori` (shared with `Outer`) on the same flank creates visual clutter. Instead, borrow the signature move from `case-circular-rings.R`: **push `lacZ` inward (`position_offset(-1.2)`) facing `Inner`, push `f1 ori` outward (`position_offset(1.2)`) facing `Outer`, and trim ribbon ends back slightly using `position_offset_ends(offset = -1.2, offset2 = -1.2)`** so both bands breathe cleanly beside the cassette bars:

{{example:circular-two-sided-cassettes}}

Look at the textbook radial choreography inside this three-ring plot:

- **Inner corridor (right):** The teal direct ribbon flows cleanly from `Inner` up to the teal `lacZ` cassette sitting along the *inner* face of `Middle`.
- **Outer corridor (left):** The twisted terracotta inversion ribbon sweeps from the terracotta `f1 ori` cassette sitting along the *outer* face of `Middle` out to `Outer`.
- **Zero visual collision along `Middle`:** Notice how every sign is physically signed in `mm`—**negative** offsets on `position_offset_ends()` pull ribbon ends slightly *inward* away from backbone edges rather than pushing outward over neighbouring cassettes!

## Radial clearance budget for real multi-ring publications {#budget}

When designing a `10–12 in` square multi-ring figure containing tracks + two-sided cassettes + outer labels, plan physical millimetres from the perimeter inward:

| Radial zone | Typical budget (`mm`) | Design guideline |
| --- | :---: | --- |
| Outer labels + elbow leaders | `18–26 mm` | Reserve via `radius = 0.78–0.84` on `coord_circular()` |
| Outer GC% track (`rings = "Outer"`) | `7–10 mm` (`thickness = 5–7`, `gap = 2–3`) | Only place on the outermost ring to protect corridors |
| Each inter-ring corridor | `16–28 mm` | Leave room for twisted inversions + `2 mm` cassette bars |
| Innermost ring interior | `>= 22 mm` radius | Keeps inner cassettes & optional center title uncrowded |

## Troubleshooting per-ring tracks and ribbon offsets {#ring-tracks-troubleshoot}

- **Track unexpectedly duplicates onto every ring:** Pass **`rings = "Outer"`** (exact group or `seq_id` name) explicitly inside `layout_track()`.
- **Error `Ring 'Inner' (r=1) and 'Outer' (r=1)`:** Add `layout_sequences(order = c("Outer", "Inner"))` so `"Outer"` is assigned outside `"Inner"`.
- **Ribbon ends push *through* adjacent cassette bars:** Check the sign on **`position_offset_ends()`**—**negative** values pull ribbon ends back cleanly for breathing clearance; positive values push outward!
- **Per-ring track Y scale flattens one ring's values:** Either split into two separate `layout_track()` IDs (as in `circular-ring-scoped-tracks`) or pass **`by = "ring"`** inside `scale_for(..., tracks = "signal", by = "ring")`.

## Balancing outer track scaling with inner corridor ribbon opacity {#multi-ring-ink}

Multi-ring figures combine **more visual planes** than any other circular plot—quantitative perimeter tracks, closed double-strand rails, two-sided cassettes, twisted inversions, and outer elbow labels. Keep visual hierarchy effortless using three restrained ink decisions:

1. **Unstroked or hairline-bordered inter-ring ribbons (`alpha = 0.42–0.48`):** Low-saturation ribbons unite matching cassettes softly without overpowering crisp dark plasmid rails or gene arrows.
2. **Rich mid-tone cassettes on both faces (`thickness = 1.8–2.4 mm`):** Slightly stronger hue contrast on `lacZ` and `f1 ori` anchors the reader's eye right onto the functional modules that actually explain evolution across rings.
3. **Calm, thin outer GC% track (`thickness = 5–7 mm`, `linewidth = 0.5–0.6`):** Using muted steel blue (`#4E8BA6`) keeps the GC% profile informative as supporting context rather than shouting louder than the plasmid lineage itself.

## Knowing when `by = "ring"` beats splitting into multiple `layout_track()` calls {#by-ring-tip}

Use **`scale_for(scale_y_continuous("Signal"), tracks = "signal", by = "ring")`** (demonstrated in `circular-multi-ring`) whenever **every ring measures the *same* biological quantity** (say, read depth or GC%) yet differs sharply in numerical range (`10–28` inner vs. `2–7` outer). By contrast, split into **separate named tracks** (`id = "sig"` on `"Outer"` + `id = "dep"` on `"Inner"`, as in `circular-ring-scoped-tracks`) whenever the two rings display **different biological modalities or units** (`GC%` vs. `Depth`)!

## Understanding signed `position_offset_ends()` in concentric corridors {#offset-ends-sign}

Always double-check the sign convention of **`position_offset_ends(offset, offset2)`** whenever trimming radial ribbons back from cassette bars: **negative values (e.g., `-1.2` mm)** pull ribbon contacts *inward away from the backbone/tick rim*, leaving crisp white air around every cassette arrow; **positive values** push ribbon contacts *outward toward/past the ring*! Inspecting a quick PDF preview at `200%` zoom confirms immediately whether ribbons kiss cassettes cleanly without overlap.

## Choosing `ggsave()` dimensions before tuning `layout_ring()` radii {#ring-export-first}

Because `layout_ring()` validates **real physical millimetre clearance** (`inside + gap + outside`), always choose your target PDF canvas size (`9 × 9`, `10 × 10`, or `12 × 12 in`) *first*. Shrinking a finished `12 in` three-ring flagship down into a `5 in` thumbnail can trigger an explicit clearance error telling you the exact millimetre deficit rather than silently crushing adjacent rings together!

## Keeping outer perimeter labels strictly on the outermost ring {#outer-only-labels}

In a three-ring comparison (`Outer`, `Middle`, `Inner`), trying to attach horizontal elbow callouts to all `40` features across all three rings quickly turns the interior corridors into tangled cobwebs! Borrow the disciplined rule from **`case-circular-rings.R`**: put **full horizontal elbow labels exclusively on the outermost ring** (`pcDNA3.1(+)`), where perimeter space expands freely outward toward all four page margins, and identify conserved cassettes on the middle and inner rings cleanly through **matching colours and radial inter-ring ribbons** (plus concise stacked ring headers right inside the 12 o'clock `angular_gap`)!

## Auditing `geom_track_area()` and `geom_track_col()` scale limits honestly {#ring-scale-honesty}

Whenever comparing `GC%` or coverage across two rings using **separate `layout_track()` calls** (`sig` and `dep`), label every mini Y axis explicitly with its unit (`"GC%"`, `"Depth"`, `"CDS cov"`) and lock clean round tick limits (`limits = c(35, 70)` vs. `c(0, 35)`). Never hide unit differences when two tracks sit in the same multi-ring figure—readers inspecting `12` o'clock axes should verify exact units within one second!

## Exporting sharp multi-ring vector figures for journal production {#ring-export-vector}

Because concentric ribbons, thin cassette arrows, and hairline outer elbow pointers all rely on crisp curves, always save final multi-ring comparisons as **vector PDF (`device = "pdf"`) or SVG (`svglite::svglite()`)** alongside a `300 dpi` PNG proofing copy. Remember to run `measure_ggchord_layout()` at those exact same physical inches so `layout_ring()` verifies every corridor's millimetre clearance deterministically prior to submission!

## Planning inner, middle, and outer track clearances before adding labels {#ring-track-clearance}

In a multi-ring graphic that carries quantitative tracks on more than one ring, every ring owns both a *spine* (backbone plus features) and an optional *halo* (attached tracks and ticks). Remember the exact radial clearance equation enforced by `layout_ring()` at your target export size: available gap between adjacent rings must fit the outer ring's inward track thickness, the inner ring's outward track thickness, and the requested `gap` in millimetres. Working out that simple arithmetic budget before placing perimeter callouts prevents frustrating collisions and last-minute trial-and-error radius tweaks.

## Why `position_offset_ends(offset, offset2)` uses negative values to pull ribbons clear {#offset-ends-detail}

Inside `position_offset_ends(offset = 0, offset2 = 0)`, the sign moves each ribbon endpoint relative to its own ring anchor along the local outward normal toward the opposite side of the link corridor. Negative values step slightly backward away from thick feature bars and backbone rails, creating a crisp breathing margin so dark CDS outlines never mash straight into coloured homology ribbons. Start with modest symmetric offsets such as `-1.2` on both ends, inspect both ends across a curved arc, and adjust asymmetrically only when one ring carries thicker two-sided cassettes than its partner.

## Avoiding accidental legend merging across multi-ring `geom_track_*()` layers {#multi-ring-legends}

When one ring displays `GC%` and an inner ring displays sequencing depth, sharing a single generic `fill` or `y` scale merges unrelated units into a misleading combined legend. Give each ring track its own explicit `id`, bind its scale cleanly via `scale_for(..., tracks = "...")`, and put exact physical units right inside each guide title (for example `GC%` versus `Depth (×)`). If both rings genuinely measure the exact same variable on identical limits, keep them on one shared scale explicitly so readers immediately see values are directly comparable.

## Inspecting seam alignment and legend placement at journal column width {#seam-legend-width}

Multi-ring figures with attached tracks tend to be square (`1:1`), yet legends stacked awkwardly along the bottom can squeeze the circular panel vertically and force `radius` inward. Moving compact legends to the right edge on landscape slides or keeping at most two concise horizontal guides beneath the circle preserves generous diameter for the concentric tracks. Export one draft directly with `device = "pdf"` or `svglite::svglite()` and zoom to `200%` around the `12` o'clock seam to verify crisp vector strokes, aligned tick baselines, and clean ribbon end caps.
