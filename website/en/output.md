Choose the physical drawing area while you can still adjust the figure. A plot that fits an R window may have too little room for labels at manuscript width.

## Save a named plot at its final size {#size}

The script draws four labelled references and writes a PDF to a temporary file at 160 × 110 mm. Find `output_file` in the code and replace the temporary path with a manuscript path to keep your copy. Passing the plot by name also records exactly which object was exported.

{{example:export-size}}

<span id="layout-results"></span>

## Preview labels and measure the layout {#preview}

Use `view_ggchord()` with the same width, height and units for a static preview. Look first at the outermost labels, axis endpoints and legend margins. For a PDF measurement, specify `device = "pdf"` and the intended page size in `measure_ggchord_layout()`. For raster output choose PNG and record the DPI. The physical size controls the space available for labels; the DPI controls raster resolution.

## Reuse a measurement for inspection {#reuse}

A measured snapshot lets a position query, a stage export and a diagnostic inspect the same placement. The [worked inspection](diagnostics.md#stages) measures a 160 × 110 mm PDF once. Measure the edited plot again after changing data, layout, device, font or size. Use `ggsave()` on the plot for the final file.

A PDF keeps linework and text as device output; a PNG fixes a pixel grid for the chosen physical dimensions. When comparing two exports, record the dimensions and device alongside the script, data selection and figure legend.
