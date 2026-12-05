Suppose three alignments produce three segments, and one of them is very short. You could draw that one more faintly and still report all three observations. Or you could decide that your figure includes only matches of at least ten alignment columns, and draw the two that qualify. Those choices lead to different conclusions about an empty area. The examples let you check exactly which segment disappears.

## Count the original segments {#before}

The three illustrative alignments span 21, 6 and 12 bases on each reference. Find all three before applying the filter. In a gapped record the alignment length counts columns and may differ from either source span. [Track the members of a summary](evidence-operations.md#validate).

{{example:dotplot-pair}}

## Set a recorded selection and map two measurements {#after}

Retain alignments of at least 10 columns. The six-column segment disappears. Of the two remaining segments, the 21-column one has 95% identity and the 12-column one has 75% in this example. Read colour against identity and linewidth against alignment length.

{{example:dotplot-length-filter}}

## Keep a row per observed HSP {#summaries}

A merged or binned interval can enclose several observed matches and the gaps between them. For `geom_dotplot_segment()`, give each observed HSP its ordered integer endpoints on both references. For `geom_dotplot_point()`, supply one observed query position and one observed subject position per row. A summary interval belongs in a ribbon or a statistics view. Keep the original table for [the comparison matrix](dotplot-matrix.md), and inspect [aggregation and provenance](evidence-operations.md) if you also need a summary.
