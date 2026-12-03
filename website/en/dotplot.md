A local alignment (HSP) places a segment in a plane. Its x positions belong to the query, and its y positions to the subject. This view needs the complete lengths of both references and an observed pair of intervals.

## Read a single segment from four coordinates {#draw}

Select MT108731.1 and MT118296.1 and take the first HSP in that direction. With both axes increasing in the usual direction, this same-strand record rises from (26,298, 7,121) to (51,139, 31,959) bp. Find those intervals on the axes and trace the segment between them.

{{example:first-dotplot}}

The plot uses ordered bounds on each reference; strand evidence determines the pairing of the segment ends. When importing an HSP, retain its source fields so the ordering and strand assignments can be checked later.

## Find the other observed segments {#adapt}

Keep the entire ordered pair. The two shorter HSPs appear below and to the left of the long line. Near query 20,376 bp and subject 403 bp, a 302 bp HSP looks like a very short mark at this scale.

{{example:dotplot-pair}}

To explain a falling segment, compare [source strand and displayed axis direction](dotplot-axes.md).
