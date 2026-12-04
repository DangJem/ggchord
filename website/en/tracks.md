Three equal windows on the 99 bp teaching reference R carry signal values of 2, 6 and 4 arbitrary units (a.u.). Each window is 33 bp wide. Use the same three rows to compare a bar, a line and their circular projection.

## Read the span and height of a bar {#domain}

The window midpoints are 17, 50 and 83 bp. A bar covers the width in `span`; the value at its midpoint determines its height. The middle bar spans bases 34–66 and reaches 6 on the signal scale.

{{example:gc-bars}}

## Overlay the same values within one band {#shared-band}

With `add_track()`, the line connects the three bar tops at their midpoints in the same band. Read the rise from 2 to 6 and the fall to 4 on a common 0–8 scale. Follow the same change around the ring below.

{{example:gc-shared-band}}

The straight view makes the three heights easy to compare. Switch to `coord_circular()` to see where the same windows fall around a molecule. Find the tallest sector around 50 bp, opposite the origin. The line and bars still share the 0–8 value scale.

{{example:circular-gc-overlay}}

## Separate thickness from the data value {#units}

The circular example reserves 12 mm for the track. A thicker band gives each signal unit more room on the page. For a recorded signal, see how to [read a bedGraph file](import-signals.md). Continue to [dense circular maps](circular-density.md) to inspect annotation spacing.
