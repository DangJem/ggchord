How do four complete bacteriophage genomes align across their entire lengths, and which protein-coding genes sit next to the strongest shared regions? This flagship chord diagram brings together every core technique from this chapter—mixed per-sequence radii and signed curvature, smooth interior ribbons, stranded gene lanes, scoped dual fill scales, and horizontal elbow-leader annotations—on four complete viral genomes around one circle.

{{figure:case-chord}}

To read the finished figure in seconds: follow the four coloured backbones (**MT108731.1**, **MT118296.1**, **OQ646790.1**, and **OR222515.1**), trace any yellow or green interior ribbon between two backbones and check its endpoints against the comma-formatted tick labels, read ribbon colour against the vertical **Identity (%)** bar on the left, and read flanking red/blue CDS arrows against the **Strand** legend at the bottom.

## Prepare reference lengths, filtered alignments, and stable CDS keys {#inputs}

The script loads `flagship_comparison_example$chord`, containing four complete reference genomes, `12` observed local alignments (HSPs), and `20` protein-coding intervals (CDS). Each HSP is at least `900 bp` long with at least `75%` sequence identity (up to the three longest hits per sequence pair), and each selected CDS retains its original recorded strand.

Crucially, the script constructs a deterministic **`feature_id`** from `seq_id`, `start`, `end`, and `strand`, and wraps long product names to 19 characters per line. That composite key guarantees every callout label attaches unambiguously to its exact gene arrow even when two different CDS share the exact same product description.

{{snippet:case-chord:inputs}}

## Draw ribbons, mixed-geometry backbones, and scoped dual fill scales {#layers}

The plot layers paint strictly from back to front: translucent ribbons first (`avoid = "smooth"`, `alpha = 0.46`), followed by coloured directional sequence arrows (`geom_seq_arrow()`), followed by stranded CDS arrows (`id = "genes"`) offset outward or inward by strand using `position_offset()`.

Two `fill` aesthetics coexist cleanly on the same canvas: the ribbon layer uses the global `scale_fill_identity_pct()` stepped palette, while `scale_for(..., layers = "genes")` isolates discrete red/blue strand colouring strictly to the gene layer.

On the polar frame itself, `coord_chord()` assigns each genome a distinct **`radius`** and signed **`curvature`**—straightening `MT108731.1` (`curvature = 0, radius = 1.08`), pulling `MT118296.1` neatly inward (`radius = 0.82, curvature = 1`), bowing `OQ646790.1` gently concave (`curvature = -0.65, radius = 1.18`), and curving `OR222515.1` mildly outward (`curvature = 0.75, radius = 1.02`)—all rotated to `start_angle = -40` with generous `gap = 21.6°` corridors between arcs.

{{snippet:case-chord:drawing}}

## Place tangent sequence names and non-overlapping elbow CDS callouts {#labels}

Two neighbouring CDS near the start of `MT108731.1` and `OQ646790.1` have closely spaced anchor points. The script splits those pairs into `text_side = "left"` (`hjust = 1`) and `text_side = "right"` (`hjust = 0`) so their labels extend cleanly away from one another instead of competing for the same space.

{{snippet:case-chord:labels}}

Verify the four selected anchors and their assigned text extension directions right from the prepared table:

{{step:case-chord:anchors}}

Every gene label layer binds directly to `layer = "genes"` with `leader = "elbow"`, `segment_linetype = "auto"` (switching any segment that crosses its own backbone cleanly to dashes), and `label_layout_repel(arrangement = "local", orientation = "horizontal", offset = 18, padding = 2.5)`. Sequence identifiers sit tangentially along the inside face (`side = "negative", offset = 17`) so the exterior perimeter remains reserved strictly for CDS names.

## Design breakdown: why each parameter earns its place {#design-table}

A flagship figure looks effortless precisely because every visual choice solves one concrete legibility problem rather than decorating the canvas. The table below summarizes the key engineering decisions in the four-genome chord plot so you can adapt them cleanly to your own viral or plasmid dataset:

| Visual decision | Parameter used | Problem it solves |
| --- | --- | --- |
| Mixed radii and signed curvature | `radius = c(...)`, `curvature = c(...)` in `coord_chord()` | Flattens the focal genome (`MT108731.1`) and curves partners cleanly to open interior ribbon breathing room |
| Generous angular separation | `start_angle = -40`, `gap = 21.6` | Prevents endpoint tick numbers (`1` and `L`) from colliding across genome junctions |
| Smooth interior ribbon paths | `avoid = "smooth"`, `alpha = 0.46` | Keeps overlapping yellow/green homology bands traceable from one backbone to the other |
| Isolated dual `fill` scales | `scale_fill_identity_pct()` + `scale_for(..., layers = "genes")` | Displays continuous identity (%) and discrete CDS strand (`+` / `-`) together without scale conflict |
| Split left/right horizontal callouts | `text_side = "left"` / `"right"` + `leader = "elbow"` | Stops adjacent CDS labels near sequence starts from fighting for the same exterior wedge |
| Backbone-aware leader lines | `segment_linetype = "auto"` | Switches leader segments to dashes wherever they cross their own coloured sequence stroke |
| Inner tangent accession names | `label_layout_fixed(side = "negative", orientation = "tangent", offset = 17)` | Keeps all four accession names visible while dedicating the full outer ring to protein product labels |

## Adapting this flagship to your own genomes {#adapt}

To substitute your own four to six viral genomes or plasmids without breaking the layout:

1. **Replace the input tables only:** Load your complete lengths via a sequence table (`seq_id`, `length`), normalized alignments via `read_blast()` or `read_paf()`, and CDS annotations via `read_gff3(feature_types = "CDS")`.
2. **Start from uniform geometry before sculpting:** Reset `radius = 1` and `curvature = 1` while running `suggest_sequence_layout()` to find the cleanest sequence order and orientations. Introduce mixed radii or a flattened focal arc (`curvature = 0`) only after the ribbons stop tangling needlessly.
3. **Inspect final callout clearance at `12 × 10 in` (or your journal's column size):** If a longer product name approaches a neighbour, tighten `stringr::str_wrap(..., width = 16)` or assign one side explicitly via `hjust = 1` / `hjust = 0` just like the `text_side` split in step 3.

## Complete runnable code and figure {#map}

Run the complete script below in a fresh R session with `ggchord v0.50.0-beta.3` installed. The published figure is rendered at `12 × 10 in` and `144 dpi`.

{{example:case-chord}}
