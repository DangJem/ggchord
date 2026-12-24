Suppose you expected to see a ribbon and cannot find it. First ask whether its two intervals reached the ribbon layer. If they did, did the layer put them on the two copies you expected? Only then does it help to inspect the final shape on the page. We will follow one known match from the input to the measured figure so you can see which question each intermediate result can answer.

## Recover the data for a particular layer {#source}

Name the ribbon layer `observed` and request its source table. The one row should still connect A 20–40 to B 30–50. These four endpoints make it easy to identify the observation through later stages.

{{example:inspect-source}}

## Trace the five stages on one device {#stages}

Measure the same one-ribbon plot for a 160 × 110 mm PDF. Export all five stages from that snapshot for the `observed` layer. Each row of the result gives the layer, stage and availability; the geometry comes from that measured layout.

First locate the one ribbon you are diagnosing. Its layer has the ID `observed`. In the full run below the measurement and stage export use that same layer.

{{step:measured-stages:observed}}

Measure the figure and request its five stages. The final table reports whether each stage can be inspected for this layer.

{{example:measured-stages}}

| Stage | What to look for |
| --- | --- |
| `source` | Rows entering this layer and original identifiers. |
| `mapped` | Variables evaluated for the layer's aesthetic mappings. |
| `statistic` | Values produced by the statistic, including denominators for coverage. |
| `position` | Placed entities, anchors and display instances reported by the layer. |
| `geometry` | The shapes represented in the final view. |

## Diagnose layout fit, export geometry and map alignment coordinates {#diagnose-and-export}

Three inspection functions let you audit any finished plot programmatically before exporting to PDF or SVG:

- **`diagnose_ggchord()`** checks physical clearance, label placement status, and clipping at the exact target canvas dimensions (`width`, `height`, `units`), returning a structured report (`action = "report"`).
- **`export_ggchord_layout()`** exports the resolved per-layer geometry, scales, and stage statuses from that same physical layout pass.
- **`track_limits()`** computes unified Y-axis limits across one or more plots for named quantitative tracks, while **`map_alignment_position()`** translates coordinates cleanly between source residue positions (`"source"`) and gapped alignment columns (`"alignment"`).

{{example:diagnostics-inspect-export}}

## Choose a check for the symptom {#checks}

| Symptom | Next observation |
| --- | --- |
| A ribbon disappears when changing a window. | Compare source endpoints, selected interval and display instance. For repeated views, select both ends explicitly. |
| A label disappears after resizing. | Use `diagnose_ggchord()` at the actual dimensions. Review its issues, placement state and possible collisions around the anchor. |
| A dot-plot slope looks reversed. | Compare biological strand evidence with the independent flip on each axis. [Review the file record](import-relations.md#reverse). |
| Several copies match one source position. | Query the panel path, axis or instance as appropriate and retain the returned identity. [See a wrapped-row query](residue-positions.md#query). |

## Avoid repeating expensive work when inspecting one plot {#performance}

First isolate the cost: time the file read, the preparation of statistics and the final layout separately, keeping the same rows and device. Read a file once into a named table and reuse that table across independent layers. For repeated geometry, position or diagnostic queries, pass the existing measurement to each operation. A new figure size or a changed plot needs a fresh measurement. Compare the resulting records and visible labels before accepting a faster workflow.
