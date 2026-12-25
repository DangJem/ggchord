A gene arrow encodes two facts simultaneously: its body spans the recorded `start..end` interval, and its arrowhead shows biological `strand` (`+` or `-`). On real genomes, coding sequences frequently overlap on opposite strands — requiring lane separation in millimetres without altering a single base coordinate.

## Separate overlapping strands into lanes {#lanes}

Each feature row supplies `seq_id`, inclusive ascending bounds (`start <= end`), and `strand`. Below, adding a minus-strand gene at `65–80 bp` on A overlaps bases `65–75` of the plus-strand gene (`60–75 bp`). Passing **`position_lanes_strand()`** places plus-strand genes outside the arc (`positive` side) and minus-strand genes inside (`negative` side) while keeping both intervals aligned radially to their exact base ticks.

{{example:chord-gene-lanes}}

## Scale up to three real phage genomes {#compare}

Now combine backbone ordering, strand lanes, and independent colour scales into a realistic multi-genome chord diagram using three complete bacteriophages from `genome_comparison_example` (`MT108731.1`, `MT118296.1`, and `OQ646790.1`):

1. Filter to substantial CDS (`>= 1200 bp`) and strong BLAST hits (`identity_pct >= 85`).
2. Draw ribbons underneath backbones so homology bands never cover sequence arrows or CDS markers.
3. Give the gene layer `id = "genes"` and the ribbon layer `id = "hits"`, then pair two `scale_for()` calls so strand fill (discrete) and identity fill (continuous) stay completely independent.
4. Place tangent sequence labels (`label_fixed(orientation = "tangent", offset = 5)`) cleanly outside each arc and set `coord_chord(fit = "labels")` so nothing clips at the panel margin.

{{example:chord-intermediate}}

Notice how cleanly this intermediate recipe bridges the 2-sequence teaching example to the four-genome [chord flagship](case-chord.md) — every mechanism is identical, just with more genomes and curated labels.

> **Related topics in Data and operations:** [Positions and labels](annotations.md), [Feature shapes with `shape_spec()`](feature-shapes.md), and [Scale scope](scale-scope.md).

Next: untangle dense pairwise alignments with automatic ordering, bundling, density stats, and clade brackets in [High-density links, groups and breaks](chord-density.md).
