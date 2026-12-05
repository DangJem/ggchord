A legend explains how colours or other visual properties encode the data. Start with the values mapped in `aes()`, then follow the scale that assigns colours, the guide that presents the values, and the layers that draw a mark in each key.

## Why does a layer appear in the legend? {#participation}

Here two teaching references, A (100 bp) and B (80 bp), each have a gene. The reference backbones map `colour` to `accver`. The genes have a fixed dark fill and use the default `show.legend = NA`, so the A and B legend keys show only the backbones.

{{step:legend-layer-participation:fixed}}

Setting `show.legend = TRUE` on the fixed gene layer lets it take part in the existing reference legend. In this example a dark arrow joins each backbone key, even though the fixed fill supplies no values for scale training. Use `show.legend = FALSE` to hide a layer's contribution, or a named setting such as `c(fill = FALSE)` to control participation for a particular aesthetic.

{{step:legend-layer-participation:forced}}

## When do layers share a key? {#combined-keys}

Now map gene `fill` to `accver`. Here `colour` and `fill` use compatible discrete scales trained on the same categories in the same order. ggchord draws the backbone and arrow together in each reference key. Each key represents a category, and the placement of the marks illustrates how to recognise them in the figure.

{{step:legend-layer-participation:shared}}

Read the mapping, breaks and guide settings together. Even when the displayed labels happen to match, different source variables can require distinct marks or guides. To express a different variable, give it a suitable scale and title. Here the backbone colour continues to identify the reference, while a [`scale_for()`](../../man/scale_for.Rd) targeting the gene layer makes its fill identify strand.

{{example:legend-layer-participation}}

## Choose category keys, a colour bar or steps {#guide-types}

| Values you want the reader to recover | Guide | What the mark tells you |
| --- | --- | --- |
| Discrete categories, such as reference or strand | `guide_legend()` | Each key identifies a category and shows its mark. |
| Numeric measurements, such as a continuously mapped signal | `guide_colourbar()` | The colour falls along a gradient with numeric ticks. |
| Percentage identity grouped into numeric intervals | [`scale_fill_pident()`](../../man/scale_fill_pident.Rd) with its default stepped colour bar | The fill identifies an interval. The length of each step is proportional to the numeric width of the interval. |

[Read the strand keys and the stepped identity bar in the same figure](styling.md#styles). The latter uses intervals bounded by 0, 50, 80, 90, 95 and 100 percent by default, with narrower colour steps near the upper end.

## Find a missing, repeated or crowded legend {#troubleshooting}

1. **Check the mapping and the layer.** Look for the intended variable inside `aes()` and check `show.legend`. For an unexpected fixed symbol, check whether a layer is forcing participation with `TRUE`.
2. **Check the scale and guide.** Compare the variables, breaks and labels used by each layer. Check which layers a `scale_for()` selects, and whether the scale or `guides()` suppresses a guide.
3. **Adjust the space.** Try `theme(legend.position = "bottom")` to move a legend, or set `legend.key.width` and `legend.key.height` with `grid::unit()` to give the marks more room. Recheck the keys at the [intended export size](output.md).

For several panels, see [Fusion panel scales and guide collection](fusion-panels-guides.md#legends).
