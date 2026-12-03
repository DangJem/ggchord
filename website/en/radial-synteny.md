A spoke gives one sequence a straight position scale while leaving an open region between references. Use this view to follow relationships radiating from one query to several subjects.

## Trace a ribbon between two spokes {#draw}

Start with the two complete phages and the first HSP. The arrows indicate the direction along each displayed backbone. Read along each spoke separately; the subject end of the band nearly reaches its terminal tick at 32,090 bp.

{{example:views-radial}}

## Give the query a second subject {#adapt}

Add OQ646790.1. Within each subject group take one observed match. Two bands now leave MT108731.1, each ending on a different subject; the query spans can have different widths. Changing `start_angle` rotates the view while `inner_radius` controls the opening around its centre.

{{example:first-radial}}

## Read a relation that crosses intermediate spokes {#routing}

A longer route in the [four-spoke case](case-radial.md) gives the ribbon room to pass around intermediate spokes. Compare its endpoints on the [chord case](case-chord.md), which uses the same observations. Route length on the page does not estimate alignment length.

Continue to [two columns for query and subject](sankey.md).
