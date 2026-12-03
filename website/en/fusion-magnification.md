On the 100 bp example reference R, two features occupy 20–35 and 60–75 bp. Choose a window of 15–40 bp. Only the first feature fits inside it.

## Derive an annotation window from the overview {#auto}

Give `fusion_magnify_auto()` the complete overview and one source interval. Set `level = "feature"` to show annotations in the new window. Look at the limits of the detail and the corresponding highlighted interval on the circle. When displaying part of an HSP, exact clipping to aligned columns needs column-level evidence.

{{example:fusion-auto-interval}}

## Prepare both leaves explicitly {#manual}

In the linear detail, mark one position inside the feature at 25 bp. Give the displayed window an instance ID. `fusion_magnify_manual()` joins the prepared detail to the circular overview at the same 15–40 bp interval. Use this route when you want to choose the detail's layers yourself.

{{example:fusion-manual-interval}}

Check that both panels actually contain the requested accession and positions. For a detail that shows individual bases, continue to [observed characters](fusion-characters.md).
