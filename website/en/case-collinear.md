Do two homologous blocks occur in the same order along four complete bacteriophage genomes, or does one genome jump across an intervening row? This flagship collinear diagram brings together every core technique from this chapter—four horizontal rows at true reference lengths, solid adjacent-row ribbons versus dashed cross-row routed ribbons, alternating above/below CDS callouts, and a crisp `10,000 bp` physical scalebar.

{{figure:case-collinear}}

To read the finished figure in seconds: trace the four coloured backbones (**MT108731.1**, **MT118296.1**, **OQ646790.1**, and **OR222515.1**), scan **solid** ribbons connecting adjacent rows first, then follow **dashed** ribbons curving cleanly past an intervening row to spot long-range matches. Use the comma-formatted local ticks and bottom `10,000 bp` scalebar to verify exact spans, and read CDS arrows and callouts against the strand legend.

## 1. Choose row order, reference lengths, and CDS keys {#inputs}

The script uses `flagship_comparison_example$collinear`, containing four complete viral genomes, `10` observed local alignments (HSPs: seven adjacent-row hits and three non-adjacent hits), and `16` selected CDS intervals. The four reference lengths and `16` CDS are shared directly with the [two-column case](case-sankey.md); row order alone decides which homology bands span across an intermediate row.

Alternating each CDS label side above or below its own row gives nearby protein names generous room while keeping every leader line anchored directly to its exact arrow.

{{snippet:case-collinear:inputs}}

The first ribbon layer renders the adjacent-row table, the next block layers individually routed cross-row ribbons on top, and directional backbone arrows draw last so arrowheads stay razor-sharp where ribbon ends meet each ruler.

{{snippet:case-collinear:drawing}}

## 2. Route non-adjacent bands cleanly past intervening rows {#layers}

Rather than letting long-range ribbons slice invisibly straight across an unrelated middle row, the script computes each hit's row-index gap and starting row, assigns a distinct outward bend, and adds a dashed outline. Changing the visual bend never alters any of the four stored endpoint coordinates (`start`, `end`, `start2`, `end2`).

{{snippet:case-collinear:routes}}

Verify the two route counts directly from the prepared tables before adding plot layers:

{{step:case-collinear:routes-count}}

## Design breakdown: why each visual choice earns its place {#design-table}

| Visual decision | Parameter / technique | Problem it solves |
| --- | --- | --- |
| Solid adjacent vs. dashed cross-row ribbons | Two separate `geom_link_ribbon()` layers | Stops long-range links from looking like hits on the middle row |
| Outward bend keyed to row distance | Computed `curvature` per cross-row link | Opens clear visual separation across multi-row jumps |
| Backbone arrows painted on top | Layer order (ribbons → arrows → genes) | Keeps sequence direction and endpoints legible |
| Alternating above/below CDS callouts | Split `side` assignment per accession | Doubles horizontal space for protein names without hiding arrows |
| Physical distance reference | `annotation_seq_scalebar(length = 10000)` | Lets readers judge kilobase spans immediately anywhere on the page |

## Adapting this flagship to your own genomes {#adapt}

1. **Swap the input tables:** Provide complete lengths (`seq_id`, `length`), normalized BLAST/PAF links via `read_blast()` or `read_paf()`, and CDS rows via `read_gff3(feature_types = "CDS")`.
2. **Test row order with `suggest_sequence_layout()` first:** Before writing custom cross-row bends, minimize crossings automatically so most homologous blocks sit on neighbouring rows.
3. **Inspect final callout clearance at `12 × 8 in`:** Adjust `gap` or flip crowded adjacent label pairs to opposite sides whenever adding longer gene descriptions.

## Complete runnable code and figure {#map}

Run the complete script in a fresh R session with `ggchord v0.50.0-beta.2` installed. The figure below is rendered at `12 × 8 in` and `144 dpi`.

{{example:case-collinear}}
