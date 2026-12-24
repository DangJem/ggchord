A gene arrow encodes two facts simultaneously: its body spans the recorded `start..end` interval, and its arrowhead shows biological `strand` (`+` or `-`). On real genomes, coding sequences frequently overlap on opposite strands — requiring lane separation in millimetres without altering a single base coordinate.

## Read one CDS before drawing it {#fields}

Each row supplies `seq_id`, inclusive ascending bounds (`start <= end`), and `strand`. A plus-strand gene at `60–75 bp` on A spans 16 bases; a minus-strand gene at `12–20 bp` on B spans 9 bases and points toward smaller coordinates.

## Separate overlapping strands into lanes {#lanes}

Adding a minus-strand gene at `65–80 bp` on A overlaps bases `65–75` of the plus-strand gene. `position_lanes_strand()` separates plus and minus strands onto distinct lanes beside the backbone while keeping both intervals aligned to the exact same tick coordinates.

{{example:chord-gene-lanes}}

## Read genes alongside an alignment ribbon {#compare}

Combine the gene table with the A–B homology ribbon (`A 20–40` ↔ `B 30–50`): A's gene lies downstream of its matched interval, whereas B's gene sits upstream of its match.

{{example:first-features}}

Next: [point and interval links](multi-sequence-links.md). For all lane-packing, follower, and label-binding strategies, see [Positions and labels](annotations.md) and [Feature shapes](feature-shapes.md).
