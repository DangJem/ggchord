A publication-ready spokes figure routinely displays **three different fill meanings at once**: continuous BLAST nucleotide identity across homology ribbons, discrete `+`/`-` strand colours across CDS arrows, and numeric depth bars inside an outer quantitative track. In plain `ggplot2`, a single global `scale_fill_*()` collides across all three layers and throws a type error. **`scale_for()`** isolates every visual scale cleanly to its exact owning layer or track, while **`theme_ggchord_*()`** sets cohesive non-data styling across the entire radial canvas.

## Isolate three simultaneous scales with `scale_for()` {#scoped-scales}

Below, a single three-spoke star renders **homology ribbons** (`id = "hits"`, continuous `identity_pct`), **strand-coloured CDS arrows** (`id = "genes"`, discrete `strand`), and a **depth column track** (`track = "depth"`, fixed slate fill with its own numeric `y` scale from `0` to `10`):

{{example:spokes-scoped-scales}}

Follow the three explicit binding contracts keeping this multi-scale star conflict-free:

1. **Ribbons own continuous `identity_pct`:** `scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits")` targets solely `geom_link_ribbon(id = "hits")`, producing the familiar Viridis-inspired step legend from deep navy (`50%`) to bright yellow (`100%`).
2. **Genes own discrete `strand`:** `scale_for(scale_fill_strand(name = "Strand"), layers = "genes")` isolates `+`/`-` colouring exclusively to `geom_gene(id = "genes")`, keeping both continuous and discrete `fill` legends separate and honest.
3. **Tracks own their numeric `y` axis:** `scale_for(scale_y_continuous("Depth", limits = c(0, 10)), tracks = "depth")` keeps the outer column scale independent of both the primary sequence `1..L` ruler and any additional tracks you might add later.

Notice the strict precedence order enforced throughout `ggchord`: **applicable local `scale_for()` rules always override global user `scale_*()` rules, which in turn override preset/inferred default scales**. Whenever adding a *second* fill-mapped track later (say, a categorical tile strip `track = "class"`), remember to specify `layers = NULL, tracks = "class"` inside `scale_for()` so the track's fill scale targets only that track and never touches `"hits"` or `"genes"`.

## Compare the three built-in `theme_ggchord_*()` presets {#themes}

Just like `ggplot2`, themes control **only non-data appearance**—canvas background, typography, legend spacing, tick stroke colour, and title weight—leaving every coordinate, ribbon polygon, and biological colour mapping strictly untouched. Compare **`theme_ggchord_minimal()`**, **`theme_ggchord_publication()`**, and **`theme_ggchord_dark()`** side by side on the identical spokes figure:

{{example:spokes-themes-compare}}

Select the preset matching your exact dissemination channel:

- **`theme_ggchord_minimal()` (left):** Strips away decorative frames for clean slide decks, exploratory HTML notebooks, and dense multi-panel `ggchord_fusion()` grids where minimal visual weight keeps the focus purely on ribbons and ticks.
- **`theme_ggchord_publication()` (middle):** Adds crisp balanced typography, clean print-ready contrast, and refined legend/margin defaults tuned specifically for manuscript PDFs and SVG figures (`case-radial.R` starts from `theme_ggchord_publication(base_size = 11)` and adds only a warm `#FFFCF5` cream canvas and bottom legend placement).
- **`theme_ggchord_dark()` (right):** Switches the canvas to deep slate charcoal with high-contrast light text—striking for dark-mode keynote presentations and vivid yellow/teal fluorescence-style identity ramps. Remember that dark backgrounds reduce readability on dark navy sequence strokes unless you lighten backbone `colour` (e.g. `"grey85"`) explicitly.

## Layering custom `theme()` tweaks cleanly on top {#polish}

When customizing a built-in theme for a journal column (say `180 mm × 150 mm`), apply minimal, targeted `theme()` adjustments *after* `theme_ggchord_publication()` rather than burying a wall of unrelated styling calls inside every script:

| Common manuscript need | Clean `theme()` adjustment | Why it beats editing layers |
| --- | --- | --- |
| Horizontal bottom colour bar saving width | `legend.position = "bottom"`, `legend.box = "vertical"` | Frees horizontal margin for 3/9 o'clock spoke labels |
| Compact key spacing on multi-legend stars | `legend.key.width = unit(11, "mm")`, `legend.spacing.y = unit(2, "mm")` | Aligns discrete `Strand` keys cleanly beside `Sequence` |
| Slight outer cushion around corner names | `plot.margin = margin(10, 14, 10, 14)` | Guards thick arrow tips across PDF/PNG/SVG renderers |
| Neutral warm paper tint for posters | `plot.background = element_rect(fill = "#FFFCF5", colour = NA)` | Softens contrast while staying crisp in print |

Remember the `ggplot2` legend guide rule shown in `case-radial.R`: **controlling a continuous colour bar's physical length and discrete steps belongs in `guides(fill = guide_coloursteps(direction = "horizontal", even.steps = FALSE, show.limits = TRUE, ...))`**, not inside `geom_link_ribbon()`. Notice also that when you use `scale_for()` on a layer with a discrete fill legend, pass `guide = guide_legend(nrow = 1, order = 1)` right inside the scoped scale so legend ordering stays reproducible across R sessions.

## Why visual hierarchy matters more than adding more colours {#hierarchy}

Many first-time spokes plots suffer from "rainbow competition": bright saturated sequence backbones fight against vivid homology ribbons, saturated gene arrows, and loud categorical track bars simultaneously. Apply a disciplined **three-tier ink budget** on every real figure:

1. **Tier 1 (primary evidence — highest contrast):** Homology ribbons (`fill = identity_pct` with moderate `alpha = 0.45–0.55`) or focal gene highlights carry the strongest hue contrast.
2. **Tier 2 (structural context — restrained mid-tones):** Sequence backbones use calm dark grey (`"grey30"`) or muted lineage hues (`linewidth = 1.0–1.2`), keeping annotations legible without stealing focus from ribbons.
3. **Tier 3 (reference scaffolding — lightest weight):** Axis ticks, elbow leader lines (`segment_linewidth = 0.23`), and background regions (`alpha = 0.18–0.22`) whisper quietly in muted grey so the eye never tires.

## Troubleshooting scale collisions and dark-theme visibility {#scales-troubleshoot}

- **Error `Discrete value supplied to continuous scale` (or vice versa):** Two layers share `fill` without isolation. Give each layer an explicit `id` (`"hits"`, `"genes"`) and wrap both fill scales inside `scale_for(..., layers = ...)`.
- **Track `fill` scale accidentally recolours `geom_gene()` arrows:** Pass **`layers = NULL, tracks = "<track_id>"`** inside `scale_for()` when targeting a track aesthetic so sequence/annotation layers remain untouched.
- **Black spoke backbones disappear on `theme_ggchord_dark()`:** Override fixed stroke colours (`colour = "grey85"`) on `geom_seq_arrow()` and check leader line colour inside `geom_gene_label()`.
- **Custom `theme(axis.line = ...)` fails to restyle one focal spoke:** Global `theme()` applies to all axes; restrict styling to one spoke using `guide_seq_axis(sequences = "Focal", theme = theme(...))` (covered in `3.4.4`), keeping element names within `axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, and `axis.title`.

## Ensuring accessible colourblind-safe palettes across spoke views {#accessibility}

Because homology comparisons routinely pair continuous identity gradients with discrete `+`/`-` gene strands and lineage backbone hues, poor palette choices can collapse completely for colourblind readers or black-and-white printouts. The built-in **`scale_fill_identity_pct()`** uses a perceptually uniform blue–green–yellow ramp modeled on Viridis principles, maintaining legible luminance contrast even in grayscale reproduction. When layering discrete sequence colours alongside ribbons, pair `scale_colour_sequence()` with restrained saturation and—whenever a plot distinguishes structural classes (`neighbour` vs. `across` links)—back colour differences up with a **redundant non-colour channel** such as `linetype` (`solid` vs. `dashed`) or `shape`, just as the four-genome flagship study demonstrates.

## How scoped scales interact with `ggchord_fusion()` multi-panel grids {#fusion-scales}

When composing side-by-side spokes panels inside `ggchord_fusion()` (as demonstrated throughout this chapter for `start_angle`, `inner_radius`, `curvature`, and `theme_ggchord_*()` comparisons), remember that **every sub-panel remains an independent `ggplot` / `ggchord` object carrying its own `scale_for()` scopes**. If you want to save horizontal space across a three-column comparison strip, hide duplicate continuous legends inside secondary panels via `scale_fill_identity_pct(guide = "none")` or collect shared legends cleanly at the fusion layout level (`layout_fusion_grid(ncol = 3)`). Also double-check `base_size` when exporting wide comparison grids: a `base_size = 11` label tuned for a single `160 mm` figure shrinks perceptually inside a three-column strip unless you export at generous physical width (`9–12 in`) or nudge `base_size` slightly higher.

## Checking legend ordering and physical key dimensions {#legend-order}

On a spokes star carrying two or three independent legends—such as **`Identity (%)`** on ribbons, **`Strand`** on CDS arrows, and **`Sequence`** on backbone arrows—`ggplot2` places legends in automatic alphabetical or registration order unless you guide it explicitly. Pass `guide = guide_legend(nrow = 1, order = 1)` inside your discrete `scale_for()` calls (as demonstrated in `case-radial.R`, where `Strand` sits neatly at `order = 1`, `Sequence` at `order = 2`, and the wide horizontal `Identity (%)` colour bar anchors cleanly beneath both via `theme(legend.box = "vertical")`). Matching `legend.key.width` (`11–12 mm`) and `legend.key.height` (`7–8 mm`) across discrete keys guarantees crisp horizontal alignment across PDF, SVG, and PNG exports.

## Avoiding silent conflicts with `scale_colour_sequence()` {#seq-colour-conflicts}

When styling sequence backbones alongside gene arrows or point links (`geom_link_line()`), remember that **`scale_colour_sequence()`** controls `colour` across layers unless isolated with `scale_for()` or paired with `fill`-based annotations. In practice, using `colour` exclusively for spoke identity (`geom_seq_arrow(aes(colour = seq_id))`) and `fill` exclusively for data-driven ribbons and genes (`scale_for(..., layers = "hits")` and `scale_for(..., layers = "genes")`) keeps every visual channel completely orthogonal and self-explanatory.

Checking the final plot in **both** full colour and quick grayscale preview confirms in ten seconds that luminance contrast carries the entire scientific hierarchy even without hue perception.
