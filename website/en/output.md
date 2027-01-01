Choose the physical drawing area while you can still adjust the figure. A plot that fits an R window may have too little room for labels at manuscript width.

## Save a named plot at its final size {#size}

The plot has two labelled arcs, A and B. Save the named plot as a 160 × 110 mm PDF. The file path is in `output_file` so you can open that exact export and inspect the label spacing.

{{example:export-size}}

Open the saved page at its intended width and look for both sequence names. If the figure is being placed in a manuscript at a smaller width, change the requested export dimensions and save again. A name that fits at 160 mm may need a different placement at the new width. Increasing PNG resolution alone adds pixels to the same physical space.

<span id="layout-results"></span>

## Preview labels and measure the layout {#preview}

Because lane thickness, track gaps, and `label_layout_repel()` clearances are solved in real millimetres, resizing an interactive RStudio pane does not reflect manuscript typography. Follow a consistent three-step physical workflow at the target publication size:

1. **Preview at target dimensions:** call `view_ggchord(p, width = 180, height = 110, units = "mm")` to inspect outermost labels, axis endpoints, and legend margins at exact physical scale (and read `preview$measurement`).
2. **Diagnose layout issues before exporting:** run `diagnose_ggchord(p, width = 180, height = 110, units = "mm")` to catch dropped, overlapping, or clipped labels before saving.
3. **Export at matching dimensions:** call `ggsave("figure.pdf", plot = p, width = 180, height = 110, units = "mm")` (keep identical `width`, `height`, and `units` for PNG or SVG).

For a standalone measurement snapshot without opening a preview, pass `device = "pdf"` and the target size to `measure_ggchord_layout()`. For raster output choose PNG and record the DPI. The physical size controls the space available for labels; the DPI controls raster resolution.

## Reuse a measurement for inspection {#reuse}

A measured snapshot lets a position query, a stage export and a diagnostic inspect the same placement. The [worked inspection](diagnostics.md#stages) measures a 160 × 110 mm PDF once. Measure the edited plot again after changing data, layout, device, font or size. Use `ggsave()` on the plot for the final file.

A PDF keeps linework and text as device output; a PNG fixes a pixel grid for the chosen physical dimensions. When comparing two exports, record the dimensions and device alongside the script, data selection and figure legend.
