A cross-panel ribbon records two observed intervals. Panel names identify where to look for them; accessions and coordinates identify what each end represents.

## Resolve both ends of an HSP {#endpoints}

In the query, MT108731.1 spans 26,298–51,139 bp in `overview`. In the subject, MT118296.1 spans 7,121–31,959 bp in `detail`. `qpanel_path` and `spanel_path` select these two views. The ribbon belongs to the composition root because it crosses the panel boundary.

{{example:first-fusion}}

## Choose a point or an interval {#point}

For a pair of observed positions, supply `qpos` and `spos` to `geom_link_line()` and identify both panels as before. A midpoint calculated from an interval is a derived position. Report that choice if its source spans matter. Use the interval ribbon when you want the reader to see both spans.

## Resolve an ambiguous endpoint {#selection}

On a repeated reference, select the displayed instance as well as the accession. In a faceted view identify the intended facet; for a nested view supply the full panel path. A Dotplot has two source axes and supports explicitly selecting an axis for a position query. Check a suspected missing endpoint with [layout diagnostics](diagnostics.md) before changing any source coordinates.

For the same region at two scales, continue to [magnification](fusion-magnification.md).
