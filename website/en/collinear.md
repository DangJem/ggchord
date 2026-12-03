Use parallel backbones when gene order or distance along a sequence is the main question. Find the two phages from the [chord diagram](chord.md) and read their coordinates from left to right.

## Find the original HSP on two rows {#draw}

Keep the same query, subject and four endpoints. `coord_collinear()` puts each reference on its own line. With proportional lengths the lower row is about half as long as the upper row; the subject end of the long band nearly reaches its right end.

{{example:views-collinear}}

## Add the remaining alignments {#adapt}

Select all HSPs for the same ordered pair. Look left of the long ribbon: the narrowest band joins 20,376–20,677 bp to 403–704 bp. At this scale a short alignment can occupy only a few pixels. Use a source window to examine the interval at greater size.

{{example:first-collinear}}

## Read nonadjacent rows {#neighbours}

In the [four-genome case](case-collinear.md), one layer connects adjacent rows and another draws longer-range relations. Trace both ends of an outer ribbon back to their own rows. If a row is reversed or moved, use its accession and tick labels to relocate each endpoint.

Compare [equal visual lengths](multi-sequence-layout.md#length), then read these matches on [radial spokes](radial-synteny.md).
