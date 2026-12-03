A cross-panel ribbon connects two intervals in different views. Panel names select the views. Sequence identifiers and bounds locate the ends within them.

## Identify both source intervals {#endpoints}

In this example the query is A at 20–40 bp in `overview` and the subject is B at 30–50 bp in `detail`. `qpanel_path` and `spanel_path` name those views. The ribbon joins them at the root of the composition.

{{example:first-fusion}}

## Choose a point or an interval {#point}

For a pair of observed positions, supply `qpos` and `spos` to `geom_link_line()` and identify both panels as before. A midpoint calculated from an interval is a derived position. Report that choice if its source spans matter. Use the interval ribbon when you want the reader to see both spans.

## Resolve an ambiguous endpoint {#selection}

On a repeated reference, select the displayed instance as well as the accession. In a faceted view, identify the facet. For a nested view, supply the full panel path. Cross-panel links can end on a sequence backbone or a registered character view. Dotplot supports position queries on a specified x or y axis. Its two-axis panels cannot currently serve as cross-panel link endpoints. Check a missing endpoint with [layout diagnostics](diagnostics.md).

For the same region at two scales, continue to [magnification](fusion-magnification.md).
