A spoke gives one sequence a straight position scale while leaving an open region between references. Use this view to follow relationships radiating from one query to several subjects.

## Trace a ribbon between two spokes {#draw}

Start with two illustrative references and one interval pair. Read along the direction arrows from each spoke's origin. The band reaches A at 20–40 bp and B at 30–50 bp.

{{example:views-radial}}

Read one spoke at a time, starting at its labelled ticks. The ribbon touches a span along each spoke. The open space between spokes simply gives the connecting band room; it has no third sequence on which to read bases. This becomes especially helpful when the query acquires another partner.

## Give the query a second subject {#adapt}

Add C, a 60 bp reference, and a row linking A at 70–75 bp to C at 10–15 bp. Two bands now leave A and end on different spokes. `start_angle` rotates the plot and `inner_radius` controls its central opening.

{{example:first-radial}}

## Read a relation that crosses intermediate spokes {#routing}

A longer route in the [four-spoke case](case-radial.md) gives the ribbon room to pass around intermediate spokes. Compare its endpoints on the [chord case](case-chord.md), which uses the same observations. Route length on the page does not estimate alignment length.

Continue to [two columns for query and subject](sankey.md).
