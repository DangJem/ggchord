A cross-panel link needs an address at each end. Think of finding a passage quoted from two books: a page number is only useful once you know which book it belongs to. Here each endpoint names its panel, its reference and the part of that reference to connect. Once those addresses are known, each panel can have a different shape and scale.

## Identify both source intervals {#endpoints}

In this example the query is A at 20–40 bp in `overview` and the subject is B at 30–50 bp in `detail`. `qpanel_path` and `spanel_path` name those views. The ribbon joins them at the root of the composition.

{{example:first-fusion}}

Trace the band backwards, starting from the vertical panel. In the table its endpoint still has the subject fields and the panel name `detail`. You can read the figure in either direction; the meaning of the fields comes from the recorded comparison. A mistaken panel name would send the lookup to a view that may not even contain that reference.

## Choose a point or an interval {#point}

For a pair of observed positions, supply `qpos` and `spos` to `geom_link_line()` and identify both panels as before. A midpoint calculated from an interval is a derived position. Report that choice if its source spans matter. Use the interval ribbon when you want the reader to see both spans.

## Resolve an ambiguous endpoint {#selection}

On a repeated reference, select the displayed instance as well as the accession. In a faceted view, identify the facet. For a nested view, supply the full panel path. Cross-panel links can end on a sequence backbone or a registered character view. Dotplot supports position queries on a specified x or y axis. Its two-axis panels cannot currently serve as cross-panel link endpoints. Check a missing endpoint with [layout diagnostics](diagnostics.md).

For the same region at two scales, continue to [magnification](fusion-magnification.md).
