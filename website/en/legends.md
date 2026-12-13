For track axes, see [Scale scope and implicit targets](scale-scope.md).

A legend explains which data values a colour, line, shape, size or character represents. A **scale** assigns visual values and chooses breaks, a **guide** presents those breaks, and a **key** is the mark drawn next to a break in a legend. Use the [guide catalogue](#guide-types) to choose a display, the [key atlas](#key-atlas) to compare all combinations of ggchord's seven built-in key roles, and the [Fusion section](#fusion-guides) for multi-panel figures.

## Why does a layer appear in the legend? {#participation}

Here two teaching references, A (100 bp) and B (80 bp), each have a gene. The reference backbones map `colour` to `seq_id`. The genes have a fixed dark fill and use the default `show.legend = NA`, so the A and B legend keys show only the backbones.

{{step:legend-layer-participation:fixed}}

Setting `show.legend = TRUE` on the fixed gene layer lets it take part in the existing reference legend. In this example a dark arrow joins each backbone key, even though the fixed fill supplies no values for scale training. Use `show.legend = FALSE` to hide a layer's contribution, or a named setting such as `c(fill = FALSE)` to control participation for a particular aesthetic.

{{step:legend-layer-participation:forced}}

Participation is decided for each break as well as for each layer. Ordinarily a layer contributes to the categories it contains. The scale can still list a level absent from that layer, for example when another layer contains it or when the scale keeps unused factor levels with `drop = FALSE`. To show a retained level with a glyph even when the layer has no matching rows, use explicit participation on that layer. If every layer uses only fixed styles, first add a data mapping to train a scale before requesting a legend.

## When do layers share a key? {#combined-keys}

Now map gene `fill` to `seq_id`. Here `colour` and `fill` use compatible discrete scales trained on the same categories in the same order. ggchord draws the backbone and arrow together in each reference key. Each key represents a category, and the placement of the marks illustrates how to recognise them in the figure.

{{step:legend-layer-participation:shared}}

Read the mapping, breaks and guide settings together. Even when the displayed labels happen to match, different source variables can require distinct marks or guides. To express a different variable, give it a suitable scale and title. Here the backbone colour continues to identify the reference, while a [`scale_for()`](../../man/scale_for.Rd) targeting the gene layer makes its fill identify strand.

{{example:legend-layer-participation}}

### One guide, one combined key or separate guides {#combination-rules}

| Mapping and scale arrangement | What to expect |
| --- | --- |
| Several layers train one discrete scale, including a scale with `aesthetics = c("colour", "fill")` | Eligible built-in marks can share a key for each break. A layer contributes only where its guide participation permits. |
| Separate discrete colour and fill scales match the same directly mapped column | Compatible guides can merge and use a compact key. Compare their titles, underlying breaks and order, printed labels, layout and any overlapping `override.aes` settings. This can work with an explicitly scoped scale as well. |
| Distinct variables happen to use the same displayed labels | The printed labels alone are insufficient for a compact combination. If the native guides still merge, ggchord can draw separate marks inside each key. Use distinct titles to show that the variables have different meanings. |
| One aesthetic carries different meanings in different layers | Give the intended layers separate scales with [`scale_for()`](../../man/scale_for.Rd) and meaningful guide titles. A shared scope trains selected layers together. `by = "layer"` gives each selected layer its own scale. |
| Two eligible layers draw the same mark | Equivalent built-in contributions of the same role and single scale source can collapse within a key. Different shapes, styles or scale sources can retain multiple marks. |
| A native geom or a `key_glyph` override joins a guide | That contribution uses its own key drawing function. A shared guide can contain both native glyphs and ggchord glyphs in separate slots. |

## Guide catalogue {#guide-types}

| Values you want the reader to recover | Guide | What the mark tells you |
| --- | --- | --- |
| Discrete categories, or selected breaks from a numeric scale | `guide_legend()` | Each key shows a glyph. It may encode colour, fill, shape, line type, line width, size, alpha, or several of these together. |
| Continuous colour or fill | `guide_colourbar()` | A gradient with numbered ticks conveys the continuous scale. |
| Colour or fill binned into numeric intervals | `guide_coloursteps()` | Colour changes at the bin boundaries. Set `even.steps = FALSE` for widths proportional to the intervals on the scale. |
| A binned non-colour aesthetic, such as point size | `guide_bins()` | Glyphs represent the bins, and ticks mark their boundaries. Pair it with a binned scale. |
| A manually supplied graphic next to the legends | `guide_custom()` | Places a `grid` grob near the other guides without training it on a scale. |
| An aesthetic whose mapping needs no legend | `guide_none()` or `guide = "none"` | Suppresses the guide while the scale still assigns the plotted values. |

Use [`guide_seq_axis()`](../../man/guide_seq_axis.Rd) for sequence coordinates. On a quantitative track, style the value axis with `guide_axis()` in the value scale and set its endpoint with [`layout_track()`](../../man/layout_track.Rd). The [ggplot2 guide index](https://ggplot2.tidyverse.org/reference/#guides) covers native guide options.

### Read a gradient, binned sizes and selected line keys {#numeric-guides}

Start with three signal values on reference A. The feature fill follows a continuous gradient, and ticks at 0, 5 and 10 locate positions on the scale.

{{step:legend-guide-types:gradient}}

Map the same signal to point size with breaks at 3 and 7. Each size now stands for a bin, with boundary ticks separating the symbols.

{{step:legend-guide-types:binned}}

Point links and Dotplot segments can map `identity_pct` to line colour. `guide_legend()` shows representative coloured strokes at chosen numeric values. For the automatic line-key styling with the ggchord palette, use [`scales_ggchord()`](../../man/scales_ggchord.Rd) with `roles = "link_pident"`. When applying [`scale_colour_link_pident()`](../../man/scale_colour_ggchord.Rd) directly, pass `guide = guide_legend()` for line keys or use its ordinary gradient guide for a colour bar.

{{example:legend-guide-types}}

### Read the ggchord-specific keys {#domain-keys}

| Mapped data | Key and reading task |
| --- | --- |
| Reference and feature type | Use category keys to identify the sequence or object. [`scale_colour_sequence()`](../../man/scale_colour_sequence.Rd) and [`scale_fill_feature_type()`](../../man/scale_fill_feature_type.Rd) supply palettes. A mapped [`shape_feature()`](../../man/shape_feature.Rd) specification can show a distinct annotation outline per category. |
| Strand | [`scale_fill_strand()`](../../man/scale_fill_strand.Rd) supplies strand colours. Gene keys can also show the arrow direction for the mapped strand. |
| Ribbon percentage identity | [`scale_fill_pident()`](../../man/scale_fill_pident.Rd) uses a proportional stepped bar. Its default boundaries are 0, 50, 80, 90, 95 and 100 percent. The fill identifies an interval; shorter steps at the high end represent narrower intervals. |
| Site or cut shape | A point key can show a stroke, circle, diamond, block or lollipop. A two-strand cut key shows the two strand marks. The glyph is schematic; read the actual source position or cut boundaries from the plot and data. |
| Residue or alignment character | Tile keys show swatches. With letters mapped to colour or fill, text and tile-plus-text keys can display the corresponding character for each break. [`scale_fill_residue()`](../../man/scale_fill_residue.Rd) supplies an explicit alphabet palette. |
| Track values and Dotplot evidence | Point, line, tile and bar geoms draw keys suited to their marks. A mapped track measurement can use a colour bar, while its height uses the track axis. In a Dotplot, match points and alignment segments can carry separate mappings; read the guide for each mark. |

[Read strand and ribbon identity on one figure](styling.md#styles), [compare residue representations](residue-positions.md#compare), or [read alignment segment colour and width](dotplot-evidence.md#after).

## Atlas of all built-in key combinations {#key-atlas}

These four-column plates cover all 127 nonempty subsets of the seven roles in the compact ggchord legend template. They use enlarged keys extracted from real plots with one compatible discrete scale. Click a plate for a larger view. The letters next to each key identify its marks.

Each plate shows one representative style per role. For variants, see [the guide catalogue](#guide-types), the [keys for tracks, Dotplots and residues](#domain-keys), and the [standalone keys in Fusion](#fusion-guides). A ribbon with [endpoint colours or tapered ends](../../man/geom_link_ribbon.Rd), for example, still uses the Ribbon role.

At render time, ggchord uses the trained legend entries and layer styles to apply the fixed layout rules to each break and check the available key space. Scale training runs separately on the data. Device measurement and adaptive guide layout can draw the keys again during the same render.

| Label | Role | Layer in the atlas |
| --- | --- | --- |
| B | Backbone | `geom_seq()` |
| G | Gene | `geom_gene()` |
| F | Feature | `geom_feature()` |
| P | Primer | `geom_primer()` |
| S | Site | `geom_site()` |
| L | Point-to-point link | `geom_link_line()` |
| R | Interval ribbon | `geom_link_ribbon()` |

### One or two roles {#atlas-pairs}

Start with the seven individual silhouettes and the 21 pairs. A curved link uses a single S-shaped stroke. A ribbon uses two curved edges with a broad strip of fill between them, so even translucent fills have room to show their colour. The profile is rotated or shortened where it joins another mark. The site stays visible beside its neighbour, and the link can extend as a tail from an annotation, a site or the upper edge of a ribbon.

{{step:legend-key-atlas:singles-pairs}}

### Three roles {#atlas-triples}

In the 35 triples, look for side-by-side annotations above the backbone, a site next to its end, and separate attachment points underneath for a link and a ribbon. Without a backbone, the gene, feature and site form a triangle. In Gene + Link + Ribbon and Feature + Link + Ribbon, the annotation keeps its link tail and the ribbon sits just below it.

{{step:legend-key-atlas:triples}}

### Four roles {#atlas-fours}

Compare the 35 four-role compositions. The gene and feature use similar-sized spaces, while a primer or site can occupy a different row. The compact template gives the link a consistent attachment order when roles compete: backbone, gene, feature, primer, site, then ribbon. The keys keep the direction of each annotation outline.

{{step:legend-key-atlas:fours}}

### Five to seven roles {#atlas-dense}

The last plate shows 21 five-role keys, seven six-role keys, and the full seven-role key. The dense layouts reserve separate space for annotations, the backbone and site, and the two relation marks. Links retain their own straight or curved route. Large marks and limited key space can trigger a staggered layout or separate slots within the same key. Real keys retain mapped or fixed styles, and each contact represents a schematic placement.

{{example:legend-key-atlas}}

[Atlas R source](../../website/examples/legend-key-atlas.R)

## Set titles, order, glyphs and spacing {#layout}

| Change | Relevant control |
| --- | --- |
| Rename the guide or its entries | Set the scale's `name` and `labels`, or use `labs()` for an ordinary aesthetic. Use `breaks` to choose displayed values and their order. Keep value labels paired with their breaks. |
| Arrange keys within one guide | Use `guide_legend(nrow = ...)` or `ncol`, or `reverse = TRUE` to reverse the key order. Use a guide-level `theme` to style one guide. |
| Arrange multiple guides | Set `order` per guide; set `theme(legend.position = ...)` for the default location and `legend.box` for the arrangement of multiple guides. Set `position` on an individual guide when it needs a different side. |
| Make a plotted mark clearer in its key | Use `guide_legend(override.aes = list(alpha = 1))` to change only the key style. Use a layer's `key_glyph` to change its drawing function. |
| Fit a guide to the page | Set `legend.key.width` and `legend.key.height` in physical units. On a colour bar reserve enough length for adjacent tick labels. [`render_policy(mode = "adaptive")`](../../man/render_policy.Rd) can reflow unconstrained guides, while explicit settings take priority. Compare at the [intended export size](output.md). |

For a plain scale, use `guides(fill = ...)` or set the scale's `guide` argument. For an independent scope, put the `guide` on the scale passed to `scale_for()` so the setting follows the intended layers. `show.legend = FALSE` removes one layer's marks, `guide = "none"` removes one scale's guide, and `theme(legend.position = "none")` hides the legend boxes.

## Collect or keep legends in Fusion {#fusion-guides}

[`ggchord_fusion()`](../../man/ggchord_fusion.Rd) offers `guides = "auto"`, `"keep"` and `"collect"`. Use `"auto"` when a containing composition may collect outside legends. Use `"keep"` to preserve a local collection boundary, and `"collect"` to gather eligible outside legends. Inside legends remain in their panels. Collected copies with equivalent meanings and appearances can deduplicate on the same side. A root theme can place the collected guides together on an outside edge.

If panels must use exactly the same mapping, target their layers by `panel_path` and `layer_id` with [`scale_for()`](../../man/scale_for.Rd). This trains a common domain. Guide collection can then gather the rendered guides. [See both operations in one Fusion example](fusion-panels-guides.md#legends).

The [six-panel flagship](case-fusion.md#map) has two guides for ribbons. **Correspondence**, labelled **Links** in the home preview, uses a discrete fill scale for ribbons added directly to the Fusion composition. Each A–B, A–C or C–D key uses a gently curved standalone ribbon that retains the layer's opacity. **Identity (%)** comes from the ribbons inside the panels. Their fill maps percentage identity, so the collected guide is a stepped colour bar.

## Find a missing, repeated or crowded legend {#troubleshooting}

1. **Check the mapping and the layer.** Look for the intended variable inside `aes()` and check `show.legend`. For an unexpected fixed symbol, check whether a layer is forcing participation with `TRUE`.
2. **Check the scale and guide.** Compare the variables, breaks and labels used by each layer. Check which layers a `scale_for()` selects, and whether the scale or `guides()` suppresses a guide.
3. **Adjust the space.** Try `theme(legend.position = "bottom")` to move a legend, or set `legend.key.width` and `legend.key.height` with `grid::unit()` to give the marks more room. Recheck the keys at the [intended export size](output.md).

For a duplicate in Fusion, also compare the panels' breaks, glyph styles, guide positions and collection policies. Check the layer scopes if the same value appears in two colours.
