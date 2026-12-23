A gene arrow has two pieces of information. Its body covers a stretch of a reference, while its tip tells you which way to read that feature. On the same reference two genes can cover some of the same bases and point in opposite directions. We will draw that case first, then add an alignment to see which genes lie next to the match.

## Read one CDS before drawing it {#fields}

One row supplies `seq_id`, the two inclusive bounds and `strand`. The gene at 60–75 bp on A spans 16 bases on the plus strand. The gene at 12–20 bp on B is on the minus strand.

## Separate the two strands {#lanes}

Add a minus-strand interval at 65–80 bp on A. It overlaps the plus-strand interval there. `position_lanes_strand()` places the two arrows in separate lanes beside the same backbone.

{{example:chord-gene-lanes}}

On A, bases 65 through 75 belong to both intervals. Read across the two lanes at one of those ticks: the two arrows pass that same coordinate even though there is space between them on the page. On the minus strand the arrow points towards the smaller coordinate.

## Read genes against an alignment {#compare}

Trace the ribbon between A at 20–40 bp and B at 30–50 bp. A's gene follows its connected interval and B's gene precedes its interval. You can read that ordering directly from the tables.

{{example:first-features}}

Next, compare [point and interval relationships](multi-sequence-links.md) using the same boundaries. For all lane-packing and label-placement strategies across coordinate systems, see [Arrange features and bind labels](annotations.md) and [Feature shapes](feature-shapes.md) in **Data and operations**.
