For a magnified view, you should be able to put a finger on exactly the same stretch of sequence in both panels. Imagine marking bases 15–40 on a 100 bp circle called R, then laying just that arc out as a straight line. A feature at 20–35 belongs inside that window, while a second one at 60–75 lies outside. The first recipe carries the in-window feature into the detail. The second uses a simpler detail to mark just one base inside it.

## Derive an annotation window from the overview {#auto}

Give `fusion_magnify_auto()` the complete overview and one source interval. Set `level = "feature"` to show annotations in the new window. Look at the limits of the detail and the corresponding highlighted interval on the circle. When displaying part of an HSP, exact clipping to aligned columns needs column-level evidence.

{{example:fusion-auto-interval}}

## Prepare both leaves explicitly {#manual}

In the linear detail, mark one position inside the feature at 25 bp. Give the displayed window an instance ID. `fusion_magnify_manual()` joins the prepared detail to the circular overview at the same 15–40 bp interval. Use this route when you want to choose the detail's layers yourself.

{{example:fusion-manual-interval}}

Check that both panels actually contain the requested accession and positions. For a detail that shows individual bases, continue to [observed characters](fusion-characters.md).
