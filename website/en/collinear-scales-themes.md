Publication-ready collinear figures frequently display three or four distinct variables simultaneously: continuous `identity_pct` on homology ribbons, discrete `strand` (`+` / `-`) on coding arrows, accession colour on backbones, and numerical depth on an outer quantitative track. Rather than forcing one shared `fill` scale or inventing non-standard aesthetic names, `ggchord` lets you keep standard `fill`, `colour`, and `y` inside `aes()` and isolate them cleanly with **`scale_for()`**.

## Isolate ribbon fill, gene fill, and track Y with `scale_for()` {#scoped-scales}

Below, three conflicting scales coexist cleanly on one linear comparison:

- **`hits`** maps continuous `identity_pct` to `fill` → `scale_for(scale_fill_identity_pct(...), layers = "hits")`.
- **`genes`** maps discrete `strand` to `fill` → `scale_for(scale_fill_strand(...), layers = "genes")`.
- **`depth`** maps numerical `val` to track `y` → `scale_for(scale_y_continuous(...), tracks = "depth")`.

{{example:collinear-scoped-scales}}

Inspect all three guides: **Identity (%)**, **Strand**, and **Depth** train strictly on their own layers or tracks without cross-talk. Because `scale_for()` locks its target at declaration time, reordering layers later never rebinds a scale accidentally.

## Compare stepped versus continuous identity colourbars {#identity-guides}

Most biologically interesting alignments cluster between `80%` and `100%` identity. A uniform linear gradient wastes most of its colour range on `0..80%` noise. **`scale_fill_identity_pct()`** places perceptual breakpoints at `0, 50, 80, 90, 95, 100`:

{{example:collinear-identity-guides}}

- **`binned = TRUE`** (default, **left**): discrete colour bands make it effortless to distinguish `> 95%` core homology from `80–90%` matches.
- **`binned = FALSE`** (**right**): smooth continuous gradient preserving the exact same biological tick spacing.

## Clean duplicate legend keys with `show.legend` {#legend-clean}

Whenever a ribbon layer maps both `fill = identity_pct` and `colour = seq_id`, `ggplot2` places a wide ribbon rectangle inside the **Sequence** legend key alongside backbone lines. Passing a named logical vector `show.legend = c(fill = TRUE, colour = FALSE)` removes that duplicate mark while preserving the **Identity (%)** bar intact:

{{example:collinear-legend-clean}}

## Switch publication and presentation themes cleanly {#themes}

Compare all three built-in `ggchord` themes side by side on the exact same linear pair:

{{example:collinear-themes-compare}}

- **`theme_ggchord_minimal()`**: airy light canvas suited for notebooks and supplementary panels.
- **`theme_ggchord_publication()`**: warm paper tone and balanced stroke weights tuned for journal PDFs.
- **`theme_ggchord_dark()`**: high-contrast slate background built for slides and posters.

## Built-in biological scales and colourblind-safe design {#biological-scales}

Using `ggchord`'s domain-specific scales consistently across your manuscript saves reviewers from re-learning colour encodings on every panel:

| Function | Primary aesthetic | Biological default and behaviour |
| --- | --- | --- |
| `scale_fill_identity_pct()` | `fill` | Perceptual `0/50/80/90/95/100%` palette for ribbons (`binned = TRUE/FALSE`) |
| `scale_colour_identity_pct()` | `colour` | Matching palette for `geom_link_line()` or ribbon outlines |
| `scale_fill_strand()` | `fill` | Distinct `+` / `-` / `.` colours for CDS and feature arrows |
| `scale_colour_strand()` | `colour` | Matching strand colour scale for primers and borders |
| `scale_colour_sequence()` | `colour` | High-contrast Okabe-Ito-inspired categorical palette keyed by `seq_id` |
| `scale_fill_sequence()` | `fill` | Matching fill palette for `"band"` linear backbones |
| `scale_seq_continuous()` | Sequence axis | Controls tick breaks, comma/kb formatters, and `placement = "shared"` / `"local"` |

Four practical accessibility and legend rules keep multi-layer collinear figures effortless to scan even in greyscale printouts:

1. **Separate luminance across layers:** Pair darker saturated CDS arrows with paler translucent homology ribbons (`alpha = 0.45–0.55`). Even after converting a PDF to black and white, coding arrows and row ticks stay razor-sharp against shaded ribbons.
2. **Suppress self-evident legends:** Whenever left-margin `geom_seq_label()` already names every row clearly, pass `scale_colour_sequence(guide = "none")` to free horizontal width for the actual genome alignment and meaningful quantitative legends (**Identity (%)**, **Strand**, **Depth**).
3. **Never confuse fixed overrides with conflicting mappings:** Passing `geom_gene(fill = "grey70")` legitimately overrides an inherited `fill` mapping; putting *both* a fixed `fill` and a local `aes(fill = ...)` inside the same layer raises an immediate error so accidental masking never reaches publication.
4. **Match `plot.margin` to outer tick labels and legends:** Pair `theme_ggchord_publication()` with `plot.margin = margin(8, 10, 8, 8, unit = "mm")` and `legend.box.spacing = unit(4, "mm")` so right-end ticks (`L`) and colourbar titles never kiss the PDF crop edge.

## Troubleshooting scale collisions and theme overrides {#scale-troubleshoot}

- **Two layers unexpectedly merge into one legend:** Assign unique `id` values (`id = "hits"`, `id = "genes"`) and wrap at least one scale in `scale_for(..., layers = "genes")`.
- **Two `scale_for()` calls claim the same channel on one layer:** `ggchord` stops loudly rather than letting one silently overwrite the other—check both `layers` and `tracks` selectors.
- **Track bars clip at the baseline or top:** Verify `scale_for(scale_y_continuous(limits = ...), tracks = "<id>")` encloses both the raw data extrema and any custom `baseline`.
- **Tweaking `axis.text.x` has no effect on row ticks:** Collinear rulers respond exclusively to dedicated `ggchord.axis.*` theme elements, keeping Cartesian panel axes cleanly separated from biological sequence coordinates.

## Scale precedence and `ggchord` theme elements {#scale-precedence}

`ggchord` resolves scales in four predictable layers:

1. **User scoped scale** (`scale_for(..., layers = ..., tracks = ...)`): highest priority for its declared targets.
2. **User global scale** (plain `scale_fill_*()`, `scale_colour_*()`): covers unclaimed layers.
3. **Domain preset scale** (such as default `scale_fill_strand()` colours on `geom_gene()`).
4. **Inferred `ggplot2` fallback scale**.

| Theme element | Controls on collinear rows | Typical adjustment |
| --- | --- | --- |
| `ggchord.axis.line` | Horizontal sequence ruler line | `element_line(colour = "grey35", linewidth = 0.4)` |
| `ggchord.axis.ticks` | Major tick marks along rows | `element_line(colour = "grey35", linewidth = 0.35)` |
| `ggchord.axis.text` | Coordinate numbers (`1..L`) | `element_text(size = 7.5, colour = "grey20")` |
| `ggchord.axis.text.offset` | Clearance between tick tip and label | `grid::unit(1.8, "mm")` |
| `legend.position` | Combined guide placement | `"right"` for wide figures, `"bottom"` for tall stacks |

When saving the same core figure for both print PDFs and dark presentation slides, keep the layers in one object (`p_base`) and swap only `+ theme_ggchord_publication()` or `+ theme_ggchord_dark()` at export time.

## Designing clean multi-legend layouts on wide vs. tall figures {#legend-layout}

Linear collinear figures typically span wider rectangles (`180 × 110 mm`) than circular chord diagrams, which changes how legends compete for canvas space:

- **On wide horizontal panels (`axis = "x"`):** Place combined guides on the right (`legend.position = "right"`) when you have `2–3` compact legends (**Identity (%)**, **Strand**, **Class**). If horizontal resolution is precious because you are displaying dense `60 kb` ticks and long gene names, switch cleanly to `legend.position = "bottom"` with `legend.box = "horizontal"` so all genome rows reclaim the full column width!
- **On tall vertical panels (`axis = "y"`):** Always favour `legend.position = "bottom"` so narrow column alignments keep generous breathing room left and right for protein annotations.
- **Give every legend an explicit, unit-carrying title:** Write `name = "Identity (%)"`, `name = "CDS strand"`, or `name = "GC (%)"` rather than raw column names like `identity_pct` or `gc_val`. Clear titles eliminate guesswork for readers scanning supplementary figures without reading the full methods section.
Keep theme overrides strictly non-data: colours, margins, font sizes, and legend spacing live inside `theme()` and `scale_*()`.

### Reusable styling list across supplementary panels

When preparing a suite of related collinear figures for one manuscript, bundle your chosen `theme_ggchord_publication()` tweaks and shared biological scales (`scale_fill_identity_pct()`, `scale_fill_strand()`) into a lightweight R list (`pub_style <- list(...)`) and add `+ pub_style` to every plot object. That keeps typography, warm paper background, axis stroke weights, and legend titles 100% consistent across every main and supplementary figure without duplicating boilerplate.

### Checking `theme_ggchord_dark()` contrast on slides

When exporting dark-mode figures for talks, verify that custom annotation colours (such as deep navy primers or dark grey leader lines) remain bright enough against the slate canvas. Switching leader stems to soft light grey (`"grey78"`) and replacing black scalebars with white ensures effortless readability from the back row of a lecture hall. Finally, explicit legend ordering (`guides(... = guide_legend(order = ...))`) keeps the quantitative identity bar pinned consistently at the top across every figure in your manuscript. Keeping colour encodings uniform across related figures lets reviewers interpret complex panels almost instantaneously.
