Rich chord diagrams routinely map three or four distinct scientific variables at once: continuous percent identity on ribbons, discrete strand (`+` / `-`) on genes, reference accession colour on backbones, and numerical read depth on an outer quantitative track. In standard `ggplot2`, two layers sharing the `fill` aesthetic are forced to share *one* fill scale—which fails immediately when one layer maps a continuous number (`0..100`) and another maps a discrete category (`"+"`, `"-"`).

`ggchord` solves this cleanly without inventing custom aesthetic names like `fill_gene` or `fill_link`. You keep writing standard `fill`, `colour`, and `y` inside `aes()`, give each layer or track a stable **`id`**, and attach ordinary `ggplot2` scales selectively using **`scale_for()`**.

## Isolate ribbon fill, gene fill, and track Y with `scale_for()` {#scoped-scales}

Below, a single chord diagram displays all three conflicting mappings together:

- **`hits`** maps continuous `identity_pct` to `fill` → `scale_for(scale_fill_identity_pct(...), layers = "hits")`.
- **`genes`** maps discrete `strand` to `fill` → `scale_for(scale_fill_strand(...), layers = "genes")`.
- **`depth`** maps numerical `val` to track `y` → `scale_for(scale_y_continuous(...), tracks = "depth")`.

{{example:chord-scoped-scales}}

Inspect the resulting legends and axes: **Identity (%)**, **Strand**, and **Depth** each train exclusively on their own target data, with zero scale conflict and zero cross-talk.

Remember one subtle rule when composing plots: `scale_for()` locks onto its target at the moment you add it. Adding explicit `layers = "hits"` or `tracks = "depth"` guarantees your scale stays pinned even when you rearrange layers later or build reusable plotting functions. Also note that two scoped scales cannot claim the exact same aesthetic channel on the exact same layer—if they overlap, `ggchord` reports the collision immediately instead of silently overwriting one scale.

## Choose stepped versus continuous percent-identity scales {#identity-guides}

BLAST and PAF alignments report percent identity from `0` to `100%`, yet most homologous blocks cluster tightly between `80%` and `100%`. A uniform linear gradient wastes nearly four-fifths of its colour spectrum on `0..80%` noise while squeezing `90%`, `95%`, and `100%` into nearly indistinguishable shades.

**`scale_fill_identity_pct()`** addresses this directly with biologically meaningful breakpoints (`0, 50, 80, 90, 95, 100`) and a proportional stepped colourbar:

{{example:chord-identity-guides}}

- **`binned = TRUE`** (default, **left**): renders discrete colour steps at `0, 50, 80, 90, 95, 100`, making it effortless to tell at a glance whether a ribbon sits above `95%` or between `80–90%`.
- **`binned = FALSE`** (**right**): produces a smooth continuous gradient while still keeping the exact same perceptual breaks cleanly spaced on the legend bar.

Pair `scale_fill_identity_pct()` with `scale_colour_identity_pct()` whenever mapping identity onto point-link lines or outlines rather than ribbon fills.

## Keep legends crisp with `show.legend` {#legend-clean}

By default in `ggplot2`, any mapped aesthetic adds its visual mark to the corresponding legend key. When a ribbon layer maps both `fill = identity_pct` and `colour = seq_id` (to tint ribbon borders by source sequence), its wide ribbon rectangle can unintentionally appear inside the **Sequence** colour legend key as well.

Passing a **named logical vector** to `show.legend` gives you surgical control over every aesthetic channel:

{{example:chord-legend-clean}}

Compare both panels: on the **right**, `show.legend = c(fill = TRUE, colour = FALSE)` on `geom_link_ribbon()` keeps the ribbon's **Identity (%)** colourbar intact while letting **Sequence** draw only clean backbone line keys. You can apply the exact same pattern to `geom_gene()` or `geom_seq_arrow()` whenever a plot carries multiple mapped aesthetics.

## How `scale_for()` resolves precedence with global and preset scales {#scale-precedence}

In `ggchord`, every scale follows a strict, predictable four-level precedence order so your explicit choices always win without silently breaking unrelated layers:

1. **User scoped scale (`scale_for(..., layers = ..., tracks = ...)`):** Highest priority for the named target layers or tracks; locked at declaration time so reordering layers never rebinds it.
2. **User global scale (plain `scale_fill_*()`, `scale_colour_*()`, etc.):** Applies across layers that are not claimed by a more specific `scale_for()` rule.
3. **Domain preset scale (e.g. `scale_fill_strand()` auto-defaults for `geom_gene()`):** Supplies biologically sensible colours when no user scale covers that layer.
4. **Inferred `ggplot2` fallback scale:** Used only when neither user rules nor domain presets apply.

### Built-in biological scales for chord diagrams

| Function | Primary aesthetic | Purpose and default behaviour |
| --- | --- | --- |
| `scale_fill_identity_pct()` | `fill` | Perceptual `0/50/80/90/95/100%` palette for ribbons (`binned = TRUE/FALSE`) |
| `scale_colour_identity_pct()` | `colour` | Matching identity palette for `geom_link_line()` or ribbon strokes |
| `scale_fill_strand()` | `fill` | Distinct `+` / `-` / `.` colours for coding arrows and features |
| `scale_colour_strand()` | `colour` | Matching strand colour scale for outlines or primers |
| `scale_colour_sequence()` | `colour` | Okabe-Ito-inspired categorical palette keyed cleanly by `seq_id` |
| `scale_fill_sequence()` | `fill` | Matching categorical fill palette for `"band"` backbones |
| `scale_seq_continuous()` | Sequence axis | Controls tick breaks, comma/kb labels, and `guide_seq_axis()` placement |

### Key `ggchord` theme elements for circular rulers

When customizing a built-in theme (`theme_ggchord_minimal()`, `theme_ggchord_publication()`, or `theme_ggchord_dark()`), pass `ggplot2::theme()` elements that target sequence axes specifically rather than Cartesian `axis.text.x`:

| Theme element | Controls | Typical adjustment |
| --- | --- | --- |
| `ggchord.axis.line` | Arc ruler backbone line | `element_line(colour = "grey35", linewidth = 0.4)` |
| `ggchord.axis.ticks` | Major tick marks around arcs | `element_line(colour = "grey35", linewidth = 0.35)` |
| `ggchord.axis.text` | Coordinate tick labels | `element_text(size = 7.5, colour = "grey20")` |
| `ggchord.axis.text.offset` | Clearance between tick tip and label | `grid::unit(1.8, "mm")` |
| `legend.position` | Placement of combined legends | `"right"` for wide figures, `"bottom"` for tall single-column panels |

## Colour accessibility and legend design on multi-layer chords {#accessibility}

A chord diagram often presents four layers of meaning to readers who may print the PDF in greyscale or view it with colour-vision deficiency. Three practical habits make your palettes hold up everywhere:

1. **Separate luminance across competing layers:** Pair dark saturated CDS arrows with paler translucent interior ribbons (`alpha = 0.40–0.50`). Even when someone converts the figure to black and white, high-contrast gene arrows and bright backbone strokes remain effortlessly distinct from shaded homology corridors.
2. **Use `scale_fill_identity_pct()` consistently across companion figures:** Keeping the exact same `0/50/80/90/95/100%` colourbar across a paper's main chord plot, collinear synteny strip, and dotplot matrix saves reviewers from re-learning a new colour code on every panel.
3. **Never duplicate redundant legend keys:** If every sequence backbone is already named clearly with `geom_seq_label()`, suppress the extra sequence colour box via `scale_colour_sequence(guide = "none")`. Freeing that column lets the **Identity (%)** colourbar and **Strand** legend sit spaciously beside the ring with zero crowding.
4. **Watch out for local `fill` overrides hiding a scale:** Remember `ggplot2` and `ggchord` layering rules: passing a fixed colour directly inside `geom_gene(fill = "grey70")` overrides any inherited `fill` mapping intentionally; putting *both* a fixed `fill` and `aes(fill = ...)` on the exact same layer triggers an immediate error so accidental masking never slips into a published figure.

## Common scale and theme troubleshooting {#scale-troubleshooting}

- **Two layers unexpectedly share one fill legend:** Assign unique `id` values to each layer (for example `id = "hits"` and `id = "genes"`) and wrap at least one of the fill scales inside `scale_for(..., layers = "genes")`.
- **Track Y ticks disappear or clip:** Verify that `scale_for(scale_y_continuous(limits = ...), tracks = "depth")` encloses the full data range (plus any custom `baseline` used by `geom_track_bar()`).
- **Theme tweak does not affect sequence tick labels:** Use `ggchord.axis.text` and `ggchord.axis.text.offset` inside `theme()`—standard Cartesian `axis.text.x` intentionally targets panel axes rather than local circular rulers.

## Switch publication and presentation themes cleanly {#themes}

`ggchord` ships ready-to-use themes tailored for sequence figures—each carefully tuning panel background, typography, axis ticks, and legend spacing without altering any biological coordinates:

- **`theme_ggchord_minimal()`**: airy light canvas suited for exploratory notebooks and clean supplementary figures.
- **`theme_ggchord_publication()`**: balanced contrast, crisp rules, and warm paper tone tuned for journal PDFs.
- **`theme_ggchord_dark()`**: deep slate background with automatically brightened default text and guides for slides and posters.

Compare all three side by side on the exact same chord diagram:

{{example:chord-themes-compare}}

If you further tweak tick fonts or axis offsets inside `theme()`, target the dedicated sequence-axis elements such as `ggchord.axis.text`, `ggchord.axis.text.offset`, or `ggchord.axis.line` rather than standard `axis.text.x`, so local circular rulers update consistently across every chord arc. Likewise, pair `theme_ggchord_publication()` with a generous `plot.margin = margin(8, 8, 8, 8, unit = "mm")` and `legend.box.spacing = unit(4, "mm")` when combining two or more legends beside outer callouts—this prevents the colourbar title or the rightmost wrapped label from grazing the PDF crop box during submission. Finally, when exporting the same plot for both a print manuscript and a dark presentation slide, save the core geometry object once as `p_base` and add only `+ theme_ggchord_publication()` or `+ theme_ggchord_dark()` at export time—never duplicate the layer stack just to swap colours.
