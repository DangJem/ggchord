Pick an accession in the left column and look for its matches on the right. Now find the same accession on the right and look for bands arriving there. These are two ways of asking about the same genome: when does it serve as a query, and when as a subject? The figure repeats each backbone for these roles. Its 16 coding sequences still refer to their original source positions, even when a label needs placing on both copies. For a first look at a sequence appearing on both sides, [trace one query and one subject](sankey.md#draw), then pick a pair in the complete figure.

## Assign each side of a pair {#inputs}

The figure uses `flagship_comparison_example$sankey`: seven adjacent-row and three cross-row HSPs retained from the [linear comparison](case-collinear.md), plus 16 CDS. The input tables retain the same endpoint coordinates when the two-column layout is applied.

The query and subject are already recorded in each alignment row. The two ribbon layers use the same identity scale for the two sets of observations. The two-column layout then places a copy of every reference on each side.

{{snippet:case-sankey:inputs}}

Inspect the two input counts. A band between neighbouring columns and a routed band between non-neighbours use different rows. Trace one of each in the finished figure.

{{step:case-sankey:routes-count}}

The adjacent and cross-row tables were selected in the linear view. Here both layers run from the query column to the subject column. Keeping the two sets separate lets the second use a lighter, outlined ribbon without changing its endpoints.

{{snippet:case-sankey:drawing}}

<a id="small-example"></a>

## Attach a label to the intended copy {#layers}

The same CDS can appear on both copies. The label table composes an instance name from the side and accession, and anchors the text to the tail of its gene arrow. Left labels extend left and right labels extend right, leaving the space between columns for interval bands.

{{snippet:case-sankey:labels}}

<a id="reading"></a>

Read the CDS names along the outside of the columns, then follow one ribbon across the gap. The width at each end gives the span on that reference. The same backbone colour on both sides identifies two copies of a single reference.

## Complete code and figure {#map}

Run the complete code in a fresh R session with ggchord v0.50.0-beta.1. The figure shown below uses a 12 × 16 in canvas at 144 dpi.

{{example:case-sankey}}
