The bundled bedGraph records pUC19 GC percentage in windows. Compare height against a numeric scale while keeping the reference and its unit in bp.

## Read three measured windows {#domain}

After `read_bedgraph()`, the first three 100 bp windows have values of 60%, 57% and 59%. Use one column per window. Drawing the linear track first makes it easy to check the span of the first bar (1–100 bp) and to locate 60% on the vertical scale.

{{example:gc-bars}}

## Overlay the same values within one band {#shared-band}

Compute each window midpoint, then let `add_track()` put columns and a line in the same band. A fixed 0–100 domain makes the heights comparable. The line crosses the top of each bar at its midpoint. Follow the same trace on the circular projection below.

{{example:gc-shared-band}}

{{example:circular-gc-overlay}}

## Separate thickness from the data value {#units}

The circular example reserves 12 mm for the track. Increasing that physical thickness gives the same percentage difference more space on the page. Another signal with a different unit needs its own value domain and axis. Continue to [dense circular maps](circular-density.md), or inspect [the input signal file](import-signals.md).
