When two or more panels depict the same sequences or gene classes, independent per-panel colour scales create two risks: either each panel silently invents its own colour mapping, or duplicate legends eat away half of the canvas. `ggchord_fusion()` separates **visual scale training** (which layers share one mapping domain) from **guide collection** (where and how finished legend boxes appear on the canvas). Understanding both halves keeps shared legends mathematically honest across panels of arbitrary coordinate types.

## Train one colour scale across selected layers {#colour}

Suppose `reference` contains sequences `A` (100 bp) and `B` (80 bp), rendered once in `coord_chord()` and once in `coord_collinear()`. Both plots assign the layer ID `id = "backbone"` to `geom_seq_arrow(aes(colour = seq_id))`. To force both layers to share a single trained `scale_colour_sequence()` domain — even if one panel later gains an extra sequence or subset — declare a target table with list-column `panel_path` and character column `layer_id`.

{{step:fusion-scales-and-guides:targets}}

Passing `scale_for(scale_colour_sequence(), layers = members)` to the Fusion root probes every listed target layer, gathers their post-transform observations before palette mapping, freezes the union domain, and injects that locked scale back into every participating layer. In the finished figure, the collected key assigns the exact same colour to `A` and `B` across both the arc view and the horizontal row view.

{{example:fusion-scales-and-guides}}

Note the distinction between `panel_path` and `layer_id`: if two different panels both name a layer `"backbone"`, the pair `("arc", "backbone")` vs. `("rows", "backbone")` addresses them unambiguously. Cross-panel `scale_for()` supports native continuous and discrete scales (`ScaleContinuous`, `ScaleDiscrete`) and rejects binned scales (`ScaleBinned`) as well as positional scopes (`y` or `tracks`). If two selected layers map columns carrying conflicting `unit` or `units` attributes on the same aesthetic, `ggchord_fusion()` stops immediately rather than merging incompatible measurements.

## Understand the three `guides` policies {#policies}

The `guides` argument on `ggchord_fusion()` controls the boundary between local child legends and root-level legend collection:

| `guides` value | Behaviour | Best suited for |
| --- | --- | --- |
| `"auto"` (default) | Allows an enclosing parent Fusion to collect this composition's outside guides | Reusable sub-compositions embedded inside larger trees |
| `"collect"` | Gathers eligible outside guides from children into the root's shared guide boxes and deduplicates identical keys | Standard side-by-side or grid figures sharing one legend |
| `"keep"` | Preserves a hard local boundary; child legends stay inside their panels and are never pulled to a parent root | Independent sub-figures or panels using conflicting legends |

Two collected guides collapse into a single shared legend box only when **all three** match: their target `side` (`top`, `bottom`, `left`, `right`), their trained scale semantics (title, variable aesthetics, limits, transform, breaks, labels), and their final graphical signature. Identical titles alone are never enough to merge two legends.

## Conflict protection when titles collide {#conflict}

Consider what happens when two panels both title their fill legend `"Kind"`, yet panel 1 maps `CDS` and `tRNA` while panel 2 maps `Promoter` and `Terminator`. Blindly merging them or dropping one would leave half the coloured arrows unexplained. During guide collection, `ggchord_fusion_collect_guides()` compares every pair of boxes from different panels that share an aesthetic channel and title: whenever their scale definitions differ, it automatically restores both panels' **local** guide boxes instead of detaching them.

{{example:fusion-guides-modes}}

Look closely at the output above: even though the root explicitly requested `guides = "collect"`, both `"Kind"` legends remain cleanly beside their own panels. If you genuinely want one combined legend covering all four categories, give both layers a shared `scale_for(scale_fill_manual(...), layers = target_table)` with the complete four-element `limits` vector so both panels share one domain and one truthful legend.

## Control placement with root `theme()` and `legend.position` {#legends}

To move collected outside guides onto the bottom, top, left, or right edge of the entire composition, apply `theme(legend.position = "bottom")` (or `"top"`, `"left"`, `"right"`) on the `ggchord_fusion()` root. When a child panel carries an explicit `inside` legend (`legend.position = c(0.8, 0.2)`), collection leaves it safely anchored inside its panel (`reason = "local_inside"`) because it does not belong to an outside side slot. Setting `theme(legend.position = "none")` on the root suppresses collected root boxes while respecting local `"keep"` boundaries.

When collected boxes stack along a side, `ggchord_fusion_shared_guides()` measures every guide grob's physical width and height in millimetres and wraps overflowing boxes into additional columns or rows with a 4–5 mm buffer. If a single native legend exceeds the entire canvas dimension minus 8 mm (`canvas - 8`), Fusion stops with an explicit message telling you to revise the native guide layout (for example, wrapping categories with `guide_legend(nrow = 2)` or switching to horizontal orientation).

## Joint styling on cross-panel root ribbons {#root-ribbons}

In addition to collecting child legends, a Fusion composition can train scales on its own root `geom_link_ribbon()` or `geom_link_line()` layers — for example, colouring every inter-panel bridge by `identity_pct` using `scale_fill_identity_pct()` on the root. When a root `identity_pct` ruler is present, `ggchord_fusion_identity_guide()` measures the real font metrics of the tick labels (`0, 50, 80, 90, 95, 100`) and chooses a default bar length that avoids colliding labels (`>= 100 mm` horizontally or `>= 85 mm` vertically when space allows). Pair that with `render_policy(mode = "fixed")` when you want to lock manual guide key widths and bar lengths across tight multi-panel exports, as demonstrated in the six-panel flagship study.


## How `ggchord_fusion_guide_semantics()` verifies legend equality {#semantics}

When deciding whether two detached child legends may collapse into one shared box, Fusion refuses to compare titles alone. Instead, `ggchord_fusion_guide_semantics()` extracts a structured contract from every candidate guide containing:
1. **Channel aesthetics**: the original unaliased aesthetic names (`colour`, `fill`, `linewidth`, etc.), stripping internal `ggchord_scope_<n>_` prefixes.
2. **Scale definition**: whether the scale is discrete or continuous, its `limits`, mapped `breaks`, continuous `transform` name, and formatted `labels`.
3. **Mapped variable & units**: the tidy expression label from each layer that contributes to the guide (`show.legend != FALSE`), together with any `unit`, `units`, or `measure` attributes attached to the underlying data column.

Only when two guides share the exact same `side`, semantics list, and rendered grob signature (ignoring autogenerated grid grob names) does `ggchord_fusion_shared_guides()` deduplicate them into a single shared key. If any detail differs — for example, a shared `"Score"` legend spanning `0..100` in one panel and `50..100` in another — both panels retain their own local legend boxes so readers can never misread a value against the wrong scale.

## Debugging guide collection and common legend pitfalls {#guide-debug}

Use this reference table whenever a collected legend disappears, duplicates, or refuses to merge:

| Symptom | Root cause in `R/fusion.R` | Clean fix |
| --- | --- | --- |
| Identical-looking `seq_id` legend appears twice | Child panels differ in `limits`, `drop`, or mapped factor order | Share one `scale_for(scale_colour_sequence(), layers = members)` target table, or add `drop = FALSE` with identical `limits` |
| Root `guides = "collect"` leaves both legends inside panels | Same legend title and aesthetic map incompatible scales (`reason = "conflicting_scale"`) | Rename titles to reflect distinct meanings, or unify both layers onto one shared `scale_for()` domain |
| A child legend stays pinned inside a plot corner | Child uses `legend.position = c(x, y)` (`reason = "local_inside"`) | Switch the child to an outside side (`"right"`, `"bottom"`) if collection is desired |
| Error: `a collected legend exceeds the canvas` | A single legend's physical width or height exceeds `canvas - 8 mm` | Wrap categories using `guide_legend(nrow = 2)` / `ncol = 2`, shorten labels, or increase export size |
| Error: `cross-panel guide boxes overlap` | Two explicit outside boxes collide at a narrow canvas dimension | Consolidate all collected guides onto one edge via root `theme(legend.position = "bottom")` |

When building multi-panel figures with an `identity_pct` colour bar alongside discrete `Sequence` and `Strand` keys, inspect `export_ggchord_layout(comp, stages = "geometry")$geometry$guide_layout` (or check `report$local_guides` and `report$collected`) to confirm which guides merged and which stayed local. Explicit, auditable guide ownership prevents subtle visual contradictions that slip past manual eye-checking on dense multi-genome figures.


## Practical rule of thumb for shared vs. local legends {#rule-of-thumb}

Before shipping a multi-panel figure, inspect every colour, fill, and line-width channel once from a reader's perspective: if two panels share a biological concept (the same accession names, the same strand convention, or the same BLAST identity gradient), bind them explicitly with `scale_for()` so the viewer reads a single unified legend; if two panels encode genuinely different taxonomies, give them distinct titles and keep `guides = "keep"` or let conflict protection hold each box beside its panel. Clarity always beats saving a few millimetres of whitespace.
