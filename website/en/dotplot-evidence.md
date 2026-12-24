Raw BLAST or PAF runs often return hundreds of short, low-identity noise hits alongside major syntenic blocks. You can either keep all records and fade weak matches visually, or screen them explicitly with **`filter_ggchord_links()`** before plotting — and document the threshold so empty regions are never mistaken for missing data.

## Filter by alignment length and map two quantitative metrics {#after}

Starting from three matches spanning `21`, `6`, and `12` alignment columns, applying a `>= 10` column filter drops the 6-column hit cleanly. On the two retained HSPs (`95%` and `75%` identity), map **`colour = identity_pct`** and **`linewidth = alignment_length`** inside `geom_dotplot_segment()` so both sequence similarity and match span are visible at a glance.

{{example:dotplot-length-filter}}

## Keep one row per observed HSP {#summaries}

A merged or binned corridor can enclose several individual alignments plus the gaps between them. For `geom_dotplot_segment()`, keep one row per observed HSP with ascending integer bounds on both references; for `geom_dotplot_point()`, supply one observed query position and one subject position per row. Use `bundle_ggchord_links()` or `stat_link_bundle()` for ribbon overviews rather than turning bundled intervals into synthetic dotplot diagonals.

> **Related topics in Data and operations:** [Evidence operations](evidence-operations.md#validate) and [Read alignments and relationships](import-relations.md).

Next: scale up to multi-sequence all-vs-all comparison grids in [Read a sequence alignment matrix](dotplot-matrix.md).
