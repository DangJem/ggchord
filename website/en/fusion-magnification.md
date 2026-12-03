The pUC19 interval from 379 to 481 bp contains both M13 binding annotations. Show it in the context of the whole plasmid and as a linear detail. Use the same inclusive bounds in both treatments below.

## Derive an annotation window from the overview {#auto}

Give `fusion_magnify_auto()` the complete overview and one source interval. Set `level = "feature"` to show annotations in the new window. Look at the limits of the detail and the corresponding highlighted interval on the circle. When displaying part of an HSP, exact clipping to aligned columns needs column-level evidence.

{{example:fusion-auto-interval}}

## Prepare both leaves explicitly {#manual}

In the second recipe the detail is its own plot. It selects only the two binding annotations and draws them as primer arrows in an explicit display window. `fusion_magnify_manual()` associates this prepared view with the overview at the same source coordinates. Use this route when the detailed view needs its own layers or design.

{{example:fusion-manual-interval}}

Check that both panels actually contain the requested accession and positions. For a detail that shows individual bases, continue to [observed characters](fusion-characters.md).
