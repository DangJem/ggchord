Start with the first step where the observation changes. A missing input record, an empty statistical window and a label suppressed at the final size call for different checks.

## Recover the data for a particular layer {#source}

Give the ribbon layer an ID and request its source table. Compare the two reference names and four endpoints with the original alignment. This works before measuring label placement. For data produced by filtering or merging, use [the lineage report](evidence-operations.md#members) to find individual source records.

{{example:inspect-source}}

## Trace the five stages on one device {#stages}

The script measures a 160 × 110 mm PDF layout, then exports all five stages of a named layer from the same snapshot. Read `stage_status` before indexing a returned table. An available table can contain zero rows; an unavailable or inapplicable stage carries a separate status.

{{example:measured-stages}}

| Stage | What to look for |
| --- | --- |
| `source` | Rows entering this layer and original identifiers. |
| `mapped` | Variables evaluated for the layer's aesthetic mappings. |
| `statistic` | Values produced by the statistic, including denominators for coverage. |
| `position` | Placed entities, anchors and display instances reported by the layer. |
| `geometry` | The shapes represented in the final view. |

## Choose a check for the symptom {#checks}

| Symptom | Next observation |
| --- | --- |
| A ribbon disappears when changing a window. | Compare source endpoints, selected interval and display instance. For repeated views, select both ends explicitly. |
| A label disappears after resizing. | Use `diagnose_ggchord()` at the actual dimensions. Review its issues, placement state and possible collisions around the anchor. |
| A dot-plot slope looks reversed. | Compare biological strand evidence with the independent flip on each axis. [Review the file record](import-relations.md#reverse). |
| Several copies match one source position. | Query the panel path, axis or instance as appropriate and retain the returned identity. [See a wrapped-row query](residue-positions.md#query). |

## Avoid repeating expensive work when inspecting one plot {#performance}

First isolate the cost: time the file read, the preparation of statistics and the final layout separately, keeping the same rows and device. Read a file once into a named table and reuse that table across independent layers. For repeated geometry, position or diagnostic queries, pass the existing measurement to each operation. A new figure size or a changed plot needs a fresh measurement. Compare the resulting records and visible labels before accepting a faster workflow.
