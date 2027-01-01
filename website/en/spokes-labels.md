A spokes plot succeeds visually when readers can identify every sequence and key gene in two seconds flat without tracing tangled leader lines or squinting at cropped margins. Because radiating spokes span all `360°` around the hub, **sequence label anchors (`anchor = "end"`, `"center"`, `"start"`)** and **selective gene label binding (`geom_gene_label()` with `leader = "elbow"`)** behave quite differently than on flat horizontal `coord_collinear()` rows. Mastering these two label layers turns cluttered exploratory stars into publication-ready figures.

## Compare `"end"`, `"center"`, and `"start"` anchors for spoke names {#anchors}

Where should an accession name sit along a radiating ruler? **`geom_seq_label()`** gives you three explicit anchor points along each displayed spoke—**`"end"`** (`pos = L`), **`"center"`** (`pos = L / 2`), and **`"start"`** (`pos = 1`). Compare all three anchors side by side on the identical three-spoke star:

{{example:spokes-seq-label-anchors}}

Match each anchor position to the density and orientation of your spokes plot:

- **`anchor = "end"` (left):** The classic default for spokes plots. Placing **Alpha**, **Beta**, and **Gamma** outward beyond their arrowheads (`offset_along = 6 mm`) keeps the inner hub and homology wedges completely clear of text. Always pair `anchor = "end"` with `coord_spokes(fit = "labels", clip = "off")` so outer names expand canvas margins automatically instead of clipping against panel edges.
- **`anchor = "center"` (middle):** Seats each label along the middle flank of its spoke (`side = "positive", offset = 5 mm`). Choose `"center"` when **outer quantitative tracks (`layout_track()`) or circular export frames leave no room past the tip**, or when mixing forward (`1`) and reversed (`-1`) spokes so every sequence name stays aligned midway along its ruler regardless of which way the arrowhead points!
- **`anchor = "start"` (right):** Tucks sequence identifiers close to the central hub (`offset_along = -5 mm`). On stars with a wide `inner_radius` (`>= 0.30`) and few inner links, hub-side labels create a compact footprint that fits cleanly into tight multi-panel manuscript grids—whereas on small hubs (`inner_radius <= 0.15`), `"start"` labels collide quickly inside the center.

Remember one crucial anchor interaction introduced in `3.4.2`: **`anchor = "end"` attaches to the *displayed* end (`pos = L`), not necessarily the outer perimeter!** When one spoke is reversed with `layout_sequences(orientation = -1)`, its `pos = L` arrowhead points *inward* toward the hub, pulling `anchor = "end"` into the center. When mixing orientations, either pass `anchor = "start"` selectively for reversed spokes or switch the entire layer to `anchor = "center"` with a clean lateral offset.

## Label only curated key genes using `feature_id` and elbow leaders {#subset-elbow}

Real phage and plasmid genomes often carry `20–80` coding sequences, half of which are annotated simply as `"hypothetical protein"`. Labelling every arrow automatically creates a thicket of overlapping boxes that hides the very genes your readers care about—recombinases, replication initiators, or resistance determinants. Instead, filter the label table down to curated loci (`key_labels <- genes[genes$name != "hypothetical", ]`), keep **`geom_gene(id = "genes")`** drawing **all** coding sequences for full genomic context, and bind **`geom_gene_label(layer = "genes")`** exclusively to `key_labels` via stable **`feature_id`** keys:

{{example:spokes-label-subset-elbow}}

Inspect how cleanly every label lands across all three angles (12 o'clock, 4 o'clock, and 8 o'clock):

1. **Full biological context stays intact:** All five CDS arrows draw faithfully on **A**, **B**, and **C**, including both unlabelled `"hypothetical"` minus-strand genes. Filtering `key_labels` hides only redundant *text*, never genomic features.
2. **Elbow leaders clarify exact gene attachment:** Passing `leader = "elbow"` draws crisp right-angle pointer lines from each horizontal name (**`recA`**, **`dnaN`**, **`parA`**) straight back to the midpoint of its owning arrow—eliminating guesswork even inside dense operons.
3. **Horizontal text prevents tilted reading fatigue:** Inside `label_layout_repel(arrangement = "local", orientation = "horizontal", side = "positive", offset = 8, padding = 1.8)`, keeping `orientation = "horizontal"` lets readers scan every gene symbol left-to-right effortlessly around all `360°`, while `arrangement = "local"` nudges each name cleanly near its own spoke instead of scattering labels across opposite wedges.

## Automated `label_layout_repel()` vs. hand-tuned `label_layout_fixed()` offsets {#repel-vs-fixed}

Two label layout engines cover every stage of figure preparation—from rapid exploratory plots to camera-ready journal covers:

| Layout strategy | Best used when | Strengths | Trade-offs |
| --- | --- | --- | --- |
| `label_layout_repel(arrangement = "local", ...)` | Everyday exploration & `5–30` curated genes | Zero manual coordinates; reacts automatically to canvas size changes | Very dense clusters near `120°` wedges may shift slightly on re-export |
| `label_layout_fixed(orientation = ..., offset = ..., offset_along = ...)` | Final publication figures (e.g., `case-radial`) | Exact millimeter-reproducible placement inside open wedges between ribbons | Must re-check offsets if `start_angle`, `order`, or export size changes |

Also double-check a subtle parameter vocabulary distinction before copying `label_layout_fixed()` inside other layers: on `geom_seq_label()`, `geom_gene_label()`, and `geom_seq_group_label()`, `label_layout = label_layout_fixed(side = ...)` expects **`"positive"`** or **`"negative"`** (signed spoke normal), whereas geometric helpers like `geom_seq_group_label(side = ...)` themselves accept spatial aliases like `"outside"` or `"auto"`. Keeping `side = "positive"`/`"negative"` inside `label_layout_fixed()` prevents silent or explicit validation errors.

## Keeping outer labels readable across every export aspect ratio {#margins}

Many users design a spokes plot interactively in a wide RStudio pane, then save a narrow square PDF (`ggsave(..., width = 6, height = 6)`) and discover that `MT108731.1` at 3 o'clock is sliced clean in half. Three habits guarantee crisp margins across PNG, PDF, and SVG alike:

1. **Always finish with `coord_spokes(fit = "labels", clip = "off")`:** `fit = "labels"` reserves margin space using actual rendered text boxes rather than bare backbone endpoints, while `clip = "off"` ensures decorative overhangs or thick arrowheads never slice cleanly at the panel edge.
2. **Test `start_angle` with long horizontal labels:** When two long accessions land exactly at 3 o'clock and 9 o'clock (`start_angle = 0` on a four-spoke star), horizontal text extends maximally sideways. Rotating to `start_angle = -45` (used in `case-radial`) places all four spokes along `45°` diagonals where horizontal text tucks smoothly inside the four corners of a square canvas!
3. **Avoid excessive `offset_along` on unrotated tall plots:** Pushing tip labels `25–30 mm` past the arrowhead inflates total plot radius and shrinks the central spokes down visually. Keep `offset_along` modest (`6–14 mm`) for clear separation from arrowheads and end tick numbers like `64,323`.

## Diagnosing clipped, overlapping, or detached spoke labels {#labels-troubleshoot}

- **Long accession name gets chopped off at the left or right edge:** Add `fit = "labels", clip = "off"` inside `coord_spokes()`, and verify `ggsave()` width is generous enough for horizontal strings extending outward from 3 and 9 o'clock.
- **Gene labels appear on the wrong arrows after filtering the table:** Check that `geom_gene()` and `geom_gene_label()` both map **`feature_id`** inside `aes()` and that `geom_gene_label()` passes `layer = "genes"` matching `geom_gene(id = "genes")`.
- **Sequence tip label collides with the final tick value (e.g., `64,323`):** Raise `offset_along` from `6` to `12–16 mm` (or place ticks on the opposite flank / switch tick orientation to `"parallel"`).
- **Text sits sideways or upside down around the lower half of the star:** Switch `label_layout = label_layout_repel(orientation = "horizontal")` (or `label_layout_fixed(orientation = "horizontal")`) for effortless upright reading, or keep tangent/normal text only on selected vertical spokes as demonstrated in `case-radial.R`.
- **One spoke's `anchor = "end"` label unexpectedly sits inside the central hub:** Check if that spoke has `orientation = -1`. Use `anchor = "start"` for reversed spokes or switch the layer to `anchor = "center"` with a lateral `offset`.

## Wrapping long gene names cleanly instead of shrinking fonts {#wrapping}

When facing verbose product descriptions such as `"DNA polymerase III subunit alpha"`, beginners often slash font size down to `2.0 pt` so strings squeeze inside a wedge—producing illegible dust in print. The flagship script `case-radial.R` demonstrates the cleaner solution: keep a comfortable `size = 3.4`, wrap long annotations with `strwrap(x, width = 19)` into compact two- to three-line blocks, and align `hjust = as.integer(xy[i, 1] < 0)` dynamically so left-hemisphere labels right-align outward and right-hemisphere labels left-align outward. Every callout stays compact, readable at journal scale, and cleanly balanced around its owning spoke.

## Translating intuitive `(right, up)` mm nudges into spoke coordinates {#offset-math}

When polishing a publication figure with `label_layout_fixed()`, thinking in screen coordinates ("nudge right `dx` mm, up `dy` mm") is far easier than reasoning in rotated spoke axes. Given a spoke sitting at polar angle `a` (radians), projecting any `(dx, dy)` pair onto the spoke's local frame takes just two orthogonal formulas: along-spoke distance `along = dx * cos(a) + dy * sin(a)` and normal distance `offset = -dx * sin(a) + dy * cos(a)`. That lets you translate any visual intuition directly into `label_layout_fixed(offset_along = along, offset = abs(offset), side = ...)` with exact millimetre reproducibility at any angle around the star.

Note that when switching a single plot between `PNG` preview and vector `PDF`/`SVG` submission, **keeping `leader = "elbow"` consistent with `segment_linewidth = 0.23`** ensures pointer lines stay crisp next to thin gene strokes at every magnification without obscuring arrowheads.
