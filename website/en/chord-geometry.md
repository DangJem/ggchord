In a classic chord diagram, every sequence sits on the same circle at radius `1` and curves smoothly with curvature `1`. That uniform ring is clean and familiar, yet real genomic stories often benefit from breaking the symmetry deliberately: pulling one dense sequence slightly outward so its labels breathe, tucking a reference inward to shorten cross-circle ribbons, or flattening a focal backbone into a straight ruler so readers can compare gene spacing like a linear diagram.

`coord_chord()` supports both **`radius`** and signed **`curvature`** as either a single global scalar or a named numeric vector keyed by `seq_id`. This lesson walks through how each parameter behaves geometrically and shows how combining them reproduces the distinctive asymmetric silhouette used in the four-genome chord flagship.

## Offset individual sequences radially with `radius` {#radius}

By default, every sequence arc lies at relative radius `1`. Passing a named vector to `coord_chord(radius = ...)` moves individual sequences radially outward (values greater than `1`) or inward (values between `0` and `1`) without changing any sequence length or coordinate tick.

Compare the uniform three-sequence circle on the **left** with the radially offset version on the **right**, where **A** steps slightly outward (`1.08`) and **B** pulls inward (`0.72`):

{{example:chord-radius-named}}

Watch what happens geometrically in the **right** panel:

- **Radial separation clarifies adjacency:** Pushing **B** inward to `0.72` creates a natural circular step between **A** and **B**. Even though the angular gap remains `14°`, the three sequences no longer compete for the exact same perimeter ring.
- **Ribbon edges follow the displaced backbone faithfully:** Both ribbons attached to **B** automatically shorten their interior sweep to anchor flush against the `0.72` arc, while keeping exact coordinates `B 45–70` and `B 15–40`.
- **Keep `radius` strictly positive and moderate:** Values between `0.65` and `1.20` read cleanly on standard publication canvases. Pulling a sequence too close to `0` squeezes its ticks and interior ribbons into an unreadable knot near the centre.
- **Prefer named vectors over positional numbers:** Always write `radius = c(A = 1.08, B = 0.72, C = 1.0)` rather than `c(1.08, 0.72, 1.0)`. That way, reordering sequences later in `layout_sequences(order = ...)` keeps `0.72` attached to **B** instead of silently shrinking whichever sequence moved into slot two.

## Bend backbones from convex arcs to straight lines and concave curves {#curvature}

The `curvature` parameter on `coord_chord()` controls how each sequence bends between its own start and end points. Unlike many circular libraries that only draw perfect circular arcs, `ggchord` treats `curvature` as a **signed bend**:

- **`curvature = 1`** (default): standard outward-curving circular arc matching the shared circumference.
- **`0 < curvature < 1`** (for example, `0.5`): gentler outward curve that flattens the backbone slightly toward a chord.
- **`curvature = 0`**: completely straight line segment connecting the sequence's start and end positions.
- **`curvature < 0`** (for example, `-0.65`): concave arc bowing *inward* toward the center of the circle.

The four-panel comparison below keeps the exact same sequences, gaps, and match (`A 20–50` ↔ `B 25–55`), changing only `curvature`:

{{example:chord-curvature-spectrum}}

Examine each panel closely:

1. **Top left (`curvature = 1`):** The classic circular chord layout where every ruler lies smoothly on one ring.
2. **Top right (`curvature = 0.5`):** The ring softens into a rounded triangle; tick spacing stays proportional along each ruler.
3. **Bottom left (`curvature = 0`):** Every sequence becomes a perfectly straight linear ruler positioned around the circle perimeter, giving you the clean reading feel of a linear track while retaining all-by-all circular symmetry.
4. **Bottom right (`curvature = -0.65`):** All three backbones bow inward toward the center, dramatically opening exterior space around the perimeter for tall tracks or dense annotation labels.

Notice one important visual caution when using negative curvature: if a ribbon connects two intervals near the middle of a deeply concave arc (like `A` in the bottom-right panel), the ribbon passes close to the bowed backbone. Pair concave arcs with moderate bend (around `-0.4` to `-0.7`) or check endpoints carefully with `gap` and `position_offset_ends()`.

## Combine per-sequence radii and signed curvature {#mixed}

Just like `radius`, **`curvature`** accepts a named vector keyed by `seq_id`. This lets you assign each genome around the circle the exact visual shape that suits its role in the figure—straight for a focal reference, classic circular arc for an inward partner, concave for an outer flanking genome, and gentle convex bend for a fourth lineage:

{{example:chord-mixed-geometry}}

Trace each of the four sequences in this minimalist layout:

- **S1** (`radius = 1.08, curvature = 0`) forms a crisp straight horizontal bar across the top, lifted slightly outward at `start_angle = -40`.
- **S2** (`radius = 0.82, curvature = 1`) pulls neatly inward on the left as a compact circular arc.
- **S3** (`radius = 1.15, curvature = -0.65`) steps outward along the bottom and bows upward into a concave cradle.
- **S4** (`radius = 1.0, curvature = 0.75`) closes the right flank with a subtle outward curve.

This exact combination of per-sequence `radius` and signed `curvature` is the geometric foundation of the four-genome chord flagship. Note that when one backbone switches to `curvature = 0` and sits horizontally across the top, automatic exterior tick marks point straight up and stay crisp—always add `fit = "labels"` and `clip = "off"` so rotated or displaced edges never get trimmed by the panel border.

## Establish visual hierarchy with focal radius and thickness {#hierarchy}

Geometry becomes even more expressive when you pair radial placement with **`geom_seq(shape = "band", thickness = ...)`**, which also accepts named values keyed by `seq_id`. Remember that `thickness` is measured in **physical millimetres (`mm`)**, independent of sequence length in base pairs:

{{example:chord-focal-thickness}}

Here `Focal` stands out unmistakably without relying on loud neon colours: its wider `4.2 mm` band and slightly outward radius (`1.10`) signal its primary role immediately, while the two comparison partners (`Ref1` and `Ref2`) step quietly inward at `0.92` with slender `1.6 mm` bands.

When using `shape = "band"`, keep `thickness` proportional to your final export canvas—`3–5 mm` feels strong and balanced on a `160 mm` figure, whereas `8 mm` overwhelms a narrow single-column panel. Also note that `thickness` controls solid `"band"` and `"double"` backbones; for the thin single-stroke `"line"` backbone, control stroke weight with `linewidth` instead.

## How curved geometry affects ticks, tracks, and labels {#interactions}

Changing a backbone's `radius` or `curvature` does more than bend one line—every layer anchored to that sequence automatically re-projects along the new local curve normal and tangent:

- **Coordinate ticks and axes:** On a straight backbone (`curvature = 0`), tick lines run strictly parallel to each other like a linear genome browser. On a concave backbone (`curvature = -0.65`), exterior tick labels diverge slightly outward while interior ticks converge toward the chord center; if interior labels look crowded on a concave arc, switch `guide_seq_axis(side = "positive")` to move them to the roomier outer side.
- **Quantitative tracks:** Because `layout_track()` wraps radially along the backbone normal, placing an outer track (`side = "positive"`) on a concave arc gives each bin *wider* arc spacing near the track top than at the base. For exact visual height comparison across mixed-curvature sequences, keep curvature gentle (`0.5`–`1.0` or `0`) on tracks where bar width matters.
- **Ribbons entering curved arcs:** Straight-sided ribbons (`route = "straight"`) meeting a strongly convex or concave backbone always interpolate smoothly along the backbone edge between `start` and `end`, so no tiny wedge gap ever opens between a ribbon fill and its host arc.

## Diagnosing common radius and curvature pitfalls {#troubleshoot}

| Symptom | Root cause | Clean fix |
| --- | --- | --- |
| Error reporting an unknown radius key (e.g., `"+"`) | Strand symbol or display order index used as key | Key `radius` and `curvature` strictly by exact `seq_id` strings |
| Neighbouring arcs overlap after changing `radius` | One sequence pushed outward or inward into an adjacent arc's end | Increase `layout_sequences(gap = ...)` or keep `radius` within `0.75–1.18` |
| Exterior labels clipped on an expanded `radius = 1.15` arc | Default `fit = "geometry"` ignores text boxes | Add `coord_chord(fit = "labels", clip = "off")` |
| `thickness` has no effect on backbone width | `geom_seq()` is using `shape = "line"` | Switch to `shape = "band"` / `"double"`, or adjust `linewidth` |
| Deeply concave ribbon grazes the middle of its own arc | Large negative `curvature` pulls midpoint inward past the chord | Moderate `curvature` to `-0.4`–`-0.65` or add `position_offset_ends()` |

Before settling on a mixed-geometry chord layout for a paper, verify that your asymmetric radii and curvatures serve clarity—for example opening label room around a crowded genome or flattening a focal reference—and mention in the caption that all sequence lengths remain strictly proportional along their respective rulers.
