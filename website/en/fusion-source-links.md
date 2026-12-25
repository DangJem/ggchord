Every cross-panel connection in `ggchord_fusion()` resolves its endpoints against the **registered source map** of the target leaf panels, never against visual screen coordinates. That guarantees every ribbon edge and landmark curve stays anchored to true biological positions (`1..L`) even when you swap coordinate systems, resize the canvas, or window one panel down to a fraction of a chromosome. This lesson covers both bridge geometries — single-position point links (`geom_link_line()`) and interval ribbons (`geom_link_ribbon()`) — together with the disambiguation selectors required whenever a sequence appears more than once.

## Connect single-position landmarks with `geom_link_line()` {#endpoints}

When an observation represents a single coordinate — such as a SNP, a restriction cut site, a transcription start site, or a catalytic residue — use `geom_link_line()` at the root of `ggchord_fusion()` and map `seq_id`, `pos`, `panel_path` on the first end alongside `seq_id2`, `pos2`, `panel_path2` on the second end. Here `ring` draws `Plasmid` (100 bp) in `coord_circular()` and `row` draws `Locus` (80 bp) in vertical `coord_collinear(axis = "y")`; three curves connect `(20, 45, 72)` on `Plasmid` directly to `(15, 42, 68)` on `Locus`.

{{example:fusion-point-links}}

Because the data frame retains both original query (`seq_id`, `pos`, `panel_path`) and subject (`seq_id2`, `pos2`, `panel_path2`) fields, you can trace any rendered curve backwards to its exact source row. `geom_link_line()` uses cubic Bezier curves oriented along the outward backbone normals by default (`route = "curve"`), or straight segments when you pass `route = "straight"`. Adjusting `curvature` scales handle length proportionally to the Euclidean distance between the two endpoints in millimetres.

## Choose between point links and interval ribbons {#point}

Match the cross-panel geom to the true geometry of your evidence table rather than collapsing spans into points silently:

| Geom | Required endpoint roles | Preserves | Typical use cases |
| --- | --- | --- | --- |
| `geom_link_line()` | `seq_id`, `pos`, `panel_path`, `seq_id2`, `pos2`, `panel_path2` | Exact point position (`1..L`) | SNPs, enzyme cuts, promoter TSS, active-site residues |
| `geom_link_ribbon()` | `seq_id`, `start`, `end`, `panel_path`, `seq_id2`, `start2`, `end2`, `panel_path2` | Exact span width and strand order | BLAST HSPs, syntenic blocks, zoom bridges, domain matches |

Both layers reject unmapped endpoint roles that do not match the canonical schema and require explicit scalar `fixed` styles or mapped aesthetics (`fill` for ribbons; `colour`, `alpha`, `linewidth`, `linetype` for both). On `geom_link_ribbon()`, mapping `strand` and `strand2` reverses endpoint order on `"-"` spans so inverted alignments visibly twist rather than hiding their orientation. If you intentionally derive a midpoint column from an interval to draw a cleaner line, document that transformation in your analysis script and caption so readers do not mistake the midpoint for an observed single-base event.

## Disambiguate repeated sequences with `instance_id` {#instances}

A bare accession name like `"B"` is unique in a chord diagram where each sequence appears once, yet **ambiguous** in a Sankey diagram (`coord_sankey()`), a faceted comparison, or a plot displaying multiple windows of the same sequence. Attempting to link `"chord"` directly to `"sankey"` without specifying which copy of `B` should receive the ribbon fails immediately with an informative ambiguity error listing every matching candidate.

To resolve that ambiguity cleanly, map `instance_id` or `instance_id2` to the exact display instance registered in the target panel. Inside `coord_sankey()`, the query bank always retains the prefix `"left:"` and the subject bank always retains `"right:"` — **even when `axis = "x"` lays the two banks out horizontally (top and bottom)**! In the example below, setting `instance_id2 = "right:B"` routes the red bridge cleanly from the single copy of `B` in the chord overview straight to the subject copy of `B` in the lower Sankey bank.

{{example:fusion-instance-links}}

The exact same selector mechanism generalizes across every multi-instance layout:

| Selector role | What it disambiguates | Value format |
| --- | --- | --- |
| `instance_id` / `instance_id2` | Multiple windows or Sankey banks of the same `seq_id` | Character string matching displayed instance (e.g. `"right:B"`, `"A_win"`) |
| `facet` / `facet2` | Faceted child plots repeating the same `seq_id` across facets | List-column of named single-value lists (e.g. `list(group = "T1")`) |
| `ring_id` / `ring_id2` | Multi-ring circular plots carrying the same sequence on two rings | Character layer/ring ID registered on that ring |

Always verify instance names explicitly when combining `coord_sankey()`, `layout_sequences(windows = ...)`, or multi-ring plots. You can inspect all registered candidate labels anytime by omitting a selector once and reading the diagnostic candidate list printed in the error message, or by calling `export_ggchord_layout()`.

## Optional endpoint constraints and validation rules {#validation}

Before drawing a single Bezier curve, `ggchord_fusion_endpoint()` validates every row independently: `start` and `end` (or `pos`) must be finite positive one-based integers; the entire requested interval must lie strictly within the panel's **visible** window (`origin .. visible_end`); conflicting `reference_namespace` or `reference_length` attributes between source and target stops the build; and panels without single-axis source maps (such as ordinary Cartesian `ggplot2` plots or `coord_dotplot()`) are rejected immediately with a clear reason if targeted explicitly. Leaving `panel_path` unmapped is forbidden on root links, preventing accidental matches against whichever panel happens to contain a matching accession name.

For `coord_grid()` panels, an interval bridge must keep all columns — including internal gaps — in consecutive forward or reverse order within a single source-backed row. Fragment alignments lacking `source_data` cannot receive source-linked bridges until you register real source coordinates via `as_ggchord_alignment(..., source_data = ...)`.


## How curve geometry and endpoint normals are computed {#normals}

Every cross-panel link projects its true biological endpoints into physical millimetre coordinates on the target device (`ggchord_fusion_front()`), recording both the `(x, y)` anchor positions and the local outward unit normal vector `(normal_x, normal_y)` perpendicular to the sequence backbone. For `geom_link_ribbon()`, Fusion samples 40 points along each interval front (`seq(boundary[1], boundary[2], length.out = 40)`) so curved circular or chord bridges hug the exact arc curvature rather than cutting chords across the circle interior.

To prevent artificial S-bends when one panel sits almost tangentially to the other, `ggchord_fusion_path()` checks the facing component of both endpoint normals: if two handles push in opposite transverse directions while approaching nearly tangentially (`min(facing) < 0.15`), Fusion flips the weaker endpoint's normal to produce one coherent arch without ever moving the biological endpoints themselves. Setting `curvature = 0` or `route = "straight"` (for `geom_link_line()`) turns curves into taut straight connectors whenever dense bundles need reduced ink density.

## Reading endpoint ambiguity and lookup error messages {#ambiguity-errors}

When a cross-panel bridge fails endpoint resolution, `ggchord_resolve_panel_interval()` emits diagnostic labels formatted as `panel_path instance "id" seq_id [origin, visible_end] (PANEL=..., ...)`. Check the most frequent error messages below:

| Error phrase | What went wrong | Exact fix |
| --- | --- | --- |
| `ambiguous endpoint for source '...'` | Same `seq_id` appears in two Sankey banks, two windows, two facets, or two rings | Add `instance_id` / `instance_id2` (e.g. `"right:B"`), `facet` / `facet2`, or `ring_id` / `ring_id2` |
| `no fully visible matching endpoint` | Requested `start..end` extends outside the target panel's displayed window or uses wrong `seq_id` | Widen the target window or clip the bridge row explicitly and document the clip |
| `unknown leaf panel '...'` | Typo in `panel_path`, or path targets an intermediate nested `ggchord_fusion()` container | Match `names(panels)` exactly, or use list-column `list(c("parent", "child"))` to hit a leaf |
| `Dotplot requires a separate dual-axis endpoint contract` | A link tried to attach straight to a `coord_dotplot()` panel | Use `map_ggchord_position(..., axis = "x" / "y")` to query dot-plot axes separately |
| `conflicting reference_namespace / reference_length` | Two panels disagree about the total length or namespace of the same `seq_id` | Ensure both panels read from the same sequence metadata table without truncating `length` |

Keeping one canonical sequence metadata table across all panels in a script eliminates length mismatches, and verifying `nrow(bridge)` against the exported `geometry` link count confirms zero rows were silently dropped. When `strand` or `strand2` contains `"-"` on a ribbon, remember to inspect your table carefully: `ggchord_fusion_endpoint()` reverses `(start, end)` to match the declared biological direction so every inverted homology match displays an honest visual twist across panels.


## Auditing bridge coverage and preserving source row identity {#coverage}

When linking dozens of SNPs, restriction cuts, or conserved syntenic blocks across two views, visual inspection alone cannot guarantee that every single input row reached the finished canvas. Use `export_ggchord_layout(comp, stages = c("source", "geometry"))` to confirm exact row correspondence: each root `geom_link_ribbon()` or `geom_link_line()` preserves its original `source_row`, resolved `from_instance` / `to_instance`, and resolved facet keys alongside its measured millimetre path coordinates. Comparing the exported row count against the input data frame catches accidental filtering, missing accessions, or unintended duplicates before publication.
