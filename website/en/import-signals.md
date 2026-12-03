A GC percentage is already a measurement. An HSP supplies a span that can contribute to a coverage estimate. Start by deciding which of those your file records.

## Read the boundaries of a measured window {#coordinates}

The installed pUC19 bedGraph records GC as a percentage. Its first interval runs from 0 up to but excluding 100. The reader keeps the file boundaries alongside the plotting interval, bases 1 through 100 inclusive, and the value 60. A shorter last window ends at the final base.

{{example:installed-signal}}

## Draw a measured signal {#display}

For interval bars, map the midpoint to `x`, the inclusive length to `width`, and the measurement to `y`. For a continuous colour strip map the measurement to `fill`. Label the value axis or colour key with its units. A [shared track](tracks.md) places a line and bars on the same scale. BigWig supplies the same core fields through [the optional rtracklayer reader](../../man/read_bigwig.Rd). A gap in a BigWig can mean a value was never supplied.

## Calculate coverage from the observed spans {#coverage}

On the query genome MT108731.1, select only matches to MT118296.1. Divide the query into 10,000 bp windows. For each window the covered fraction is the number of distinct bases touched by at least one input interval divided by the actual length of the window. Overlapping matches can contribute the same covered base only once.

{{example:coverage-pair}}

## Compare subjects on a common scale {#domains}

Keep all subjects and split the panel by subject. The reference and the value scale from zero to one stay fixed across panels. Compare the same horizontal window vertically to see which subject contributes different coverage.

{{example:coverage-facets}}

## Inspect the denominator and contributing records {#members}

Export the statistic for the named layer and inspect `covered`, `denominator` and `source_rows`. For a 64,323 bp genome, the final window has 4,323 bases. To count multiple contributions from overlapping observations use mean depth; label its scale separately from a covered fraction.

{{example:window-members}}

[Trace all five stages](diagnostics.md) · [Choose a physical output size](output.md)
