In the previous pages you bridged two panels with an interval ribbon (`geom_link_ribbon()`). Cross-panel links work identically for **single-position point pairs** (`geom_link_line()`), letting you connect restriction cuts, SNPs, or catalytic landmarks from an overview panel straight to their counterparts in a detail panel.

## Connect single positions across panels {#endpoints}

Here the left panel (`ring`) draws `Plasmid` (100 bp) in `coord_circular()` and the right panel (`row`) draws `Locus` (80 bp) in vertical `coord_collinear(axis = "y")`. Supply `pos`, `pos2`, `panel_path`, and `panel_path2` to `geom_link_line()` at the root of `ggchord_fusion()` so each curve anchors precisely to its true coordinate inside its panel's own coordinate system.

{{example:fusion-point-links}}

Trace any curve backwards from `row` to `ring`: the table still preserves the original query (`seq_id`, `pos`, `panel_path`) and subject (`seq_id2`, `pos2`, `panel_path2`) fields. A mistaken panel name would send the lookup to a view that may not even contain that reference and fail immediately with a clear error.

## Choose a point link or an interval ribbon {#point}

Use `geom_link_line()` whenever your observation is a single base or residue coordinate (`pos`, `pos2`); keep `geom_link_ribbon()` whenever you have interval bounds (`start..end`, `start2..end2`) so span widths stay visible. If you compute a midpoint from an interval, document that choice explicitly.

## Resolve repeated or nested endpoints {#selection}

On a repeated reference, map `instance_id` / `instance_id2` alongside `seq_id`. For nested `ggchord_fusion()` panels, join nested names with `/` (such as `"top/overview"`). Cross-panel links can anchor on any single-axis backbone or registered `coord_grid()` panel; two-axis `coord_dotplot()` panels support position queries via `map_ggchord_position()` rather than direct link endpoints. Audit missing endpoints anytime with [layout diagnostics](diagnostics.md).

Next: magnify one region of the same sequence automatically or manually in [Automatic and manual magnification](fusion-magnification.md).
