On a closed plasmid circle, two structural situations require special care beyond simple bars: **annotations that wrap across the coordinate origin (`L → 1`)**, and **dense multi-type annotations** (promoters, RBSs, origins, and CDSs) competing for limited interior arc space. Using the **`segments`** list-column, **`shape_spec()`** presets, and **priority lane packing** keeps every biological feature faithful to its exact base coordinates and visually distinct.

## Follow a segmented annotation across base `1` {#origin}

The real [pETDuet-1 map](plasmid-duet.md) contains a T7 promoter spanning **`5,404–5,420 bp`** and wrapping straight across the origin onto **`1–2 bp`**. Never flatten that promoter into `start = 1, end = 5420`—doing so paints a tiny `19 bp` promoter over the *entire* `5.4 kb` plasmid! Instead, attach both ascending pieces inside a **`segments`** list-column on one single feature row so `ggchord` knows both segments belong to the exact same biological annotation meeting smoothly at 12 o'clock:

{{step:circular-split-origin:pieces}}

Run the complete plot and inspect twelve o'clock to confirm that the single promoter spans cleanly across `5,420 → 1` without wrapping the wrong way around the plasmid:

{{example:circular-split-origin}}

Notice three scientific guarantees delivered by `segments`:

1. **One row, one biological identity:** Keeping both pieces inside one feature row prevents duplicating counts when summarizing total promoters or binding one shared `geom_feature_label()`.
2. **Every piece stays strictly ascending (`start <= end`):** `5404..5420` and `1..2` preserve genuine 1-based closed coordinates—no negative offsets or `5422` fake overflow indices!
3. **Origin closure renders seamlessly:** Along the closed `coord_circular()` seam at 12 o'clock, both curved pieces fuse smoothly into a single uninterrupted `19 bp` arc.

## Customize circular feature silhouettes with `shape_spec()` {#directions}

Plasmid maps distinguish feature classes through **both shape and colour** so readers separate CDSs, promoters, terminators, and point motifs even in grayscale prints. Compare **`"arrow_block"`**, **`shape_spec("arrow_flush", head_length = 2.6)`**, **`"block"`**, and midpoint **`geom_site(shape = "diamond")`** around one plasmid ring:

{{example:circular-shape-presets}}

Match each silhouette to standard molecular-biology diagramming conventions:

- **`shape = "arrow_block"` (teal):** Classic tapered plasmid arrow combining a curved rectangular body with a proportional triangular head—the default workhorse for CDSs, antibiotic resistance genes, and directional origins.
- **`shape_spec("arrow_flush", head_length = 2.6)` (terracotta):** Sharp flush-backed arrow with an explicitly tuned physical arrowhead length (`2.6 mm`), ideal for compact promoters or short cassettes where oversized default heads distort body width.
- **`shape = "block"` (amber):** Non-directional curved band reserved for unstranded regions, multiple cloning sites (MCS), or sequence tags.
- **`geom_site(shape = "diamond")` (slate blue):** Point marker seated cleanly on a single base coordinate (`pos = 890`)—note that `geom_site(side = ...)` accepts `"auto"`, `"positive"`, `"negative"`, or `"both"` (never `"inside"`!).

## Keep long CDSs outermost with priority lane packing {#priority}

Default lane packing arranges overlapping features strictly by start coordinate, which occasionally shuffles a short `35 bp` RBS onto the prominent outer ring while pushing a `520 bp` coding sequence awkwardly inward. Passing **`position = position_lanes(side = "inside", order = "priority", priority = ~ end - start + 1, clearance = 2.0, lane_gap = 1.4)`** guarantees that the **longest features occupy the outermost lane beside the DNA rail**, while shorter nested elements pack crisply inward in concentric tiers—the exact technique used in the [pUC19 map](case-circular.md):

{{example:circular-priority-lanes}}

Inspect the concentric hierarchy inside `pPri`: `long_CDS` (`521 bp`) claims Lane 1 right inside the double-strand backbone; `med_CDS` (`301 bp`) steps cleanly into Lane 2; `short_prom` (`101 bp`) drops inward to Lane 3; and the tiny `rbs` (`36 bp`) tucks neatly inside—preserving exact radial alignment at every overlapping base position!

## Summary table of circular interval controls {#interval-table}

| Control | Function | Key options / values | Purpose |
| --- | --- | --- | --- |
| `segments` | Feature `data.frame` column | List-column of `data.frame(start, end)` | Wraps one feature cleanly across `L → 1` |
| `shape` | `geom_feature()` / `geom_gene()` | `"arrow_block"`, `"arrow_flush"`, `"block"` | Distinguishes directional vs. unstranded intervals |
| `shape_spec()` | Passed to `shape` | `head_length` (`mm`), width ratio | Fine-tunes physical arrowhead geometry |
| `order = "priority"` | `position_lanes()` | Paired with `priority = ~ end - start + 1` | Keeps long CDSs outermost, short motifs inward |
| `clearance`, `lane_gap` | `position_lanes()` | Physical `mm` | Sets gap from rail and between concentric lanes |

## Diagnosing origin-spanning and lane-packing mistakes {#interval-troubleshoot}

- **A short promoter wraps around `99%` of the entire plasmid:** Check whether it spans `L → 1` with `start = 1, end = 5420` without a `segments` list-column! Split into ascending pieces `c(5404, 1)` and `c(5420, 2)` inside `segments`.
- **Error `side must be one of auto, positive, negative, both` on `geom_site()`:** Replace `"inside"`/`"outside"` with **`"negative"`** or **`"positive"`**.
- **Short RBS pushes a long CDS deep inside the ring:** Switch `position_lanes()` to `order = "priority", priority = ~ end - start + 1` so gene length dictates lane prominence.
- **Two adjacent curved arrowheads touch despite lane packing:** Increase `lane_gap` from `1.4` to `2.0` (`mm`) or lower feature `thickness` slightly inside `geom_feature()`.
- **Origin-wrapping feature shows a gap in its arrowhead:** Confirm the two segments touch cleanly at `end = L` and `start = 1` (1-based closed coordinates, never `0` or `L + 1`).

## Constructing `segments` safely inside `dplyr` pipelines {#segments-dplyr}

When ingesting real GenBank records exported with `join(5404..5420,1..2)`, build the **`segments`** list-column cleanly in base R or `dplyr` without flattening rows:

- Keep `start = 1`, `end = 5420` (or the bounding metadata required by validators) on the parent row solely as a lightweight container—**never** forget to attach `segments = list(data.frame(start = c(5404, 1), end = c(5420, 2)))` so `ggchord` renders only the two real pieces (`17 bp + 2 bp = 19 bp`), not a bogus `5,420 bp` ring!
- Always keep **both** segment rows in ascending closed order (`start <= end`, strictly within `1..L`).
- Remember that **if a plasmid carries multi-exon eukaryotic genes (such as CMV-driven introns inside `pcDNA3.1(+)`)**, the exact same `segments` list-column draws individual exons joined seamlessly by thin intron connectors!

## Understanding how `shape_spec()` keeps arrowheads uniform across plasmid sizes {#shape-spec-scale}

On a naive coordinate plot, an arrow spanning `100 bp` versus an arrow spanning `1,200 bp` scales its head proportionally—turning short promoters into tiny invisible needles and giant CDSs into bulky wedges! **`shape_spec("arrow_flush", head_length = 2.6)`** locks the physical arrowhead length in **millimetres (`mm`)**, keeping every arrow tip visually harmonious across `50 bp` regulatory boxes and `1,500 bp` coding genes alike! Test `head_length` between `1.6 mm` (delicate promoters on dense `pUC19` maps) and `3.0 mm` (bold teaching diagrams).

## Choosing `side = "inside"` versus `"outside"` on `position_lanes()` {#lane-sides}

Most classic cloning plasmid maps pack all CDSs, promoters, and origins **inside** the double-strand backbone (`side = "inside"`) so the outer perimeter stays completely free for crisp horizontal elbow labels, primers, and unique restriction cuts. Reverse that convention (`side = "outside"`) only when the **circular interior already carries internal repeat chords (`3.6.6`) or a deep inner GC% area track (`3.6.7`)**—keeping every biological modality on its own clean concentric band without overlapping strokes!

## Auditing `priority` order when several genes share identical lengths {#priority-ties}

If two overlapping genes carry the exact same base length (`300 bp` each), `priority = ~ end - start + 1` breaks ties deterministically by input row order (then start coordinate). To promote one specific biological feature class (say, always keeping `CDS` on Lane 1 and pushing `promoter` or `RBS` inward regardless of size), encode a composite formula such as **`priority = ~ ifelse(type == "CDS", 1e6, 0) + (end - start + 1)`**! That single transparent expression guarantees clean publication hierarchy on even the busiest `50+` feature expression vectors.

## Standardizing feature shapes and colours across molecular cloning maps {#shape-conventions}

Readers scanning molecular-cloning papers expect immediate visual grammar across vectors. Adopting a consistent project-wide palette and shape table eliminates guesswork across every plasmid in your manuscript:

- **Coding sequences & selection markers (`AmpR`, `KanR`, `GFP`, `Cas9`):** `shape = "arrow_block"` with rich distinct hues (`#B54F39` resistance, `#2A837C` reporter/cargo).
- **Promoters & operators (`T7`, `CMV`, `lacO`):** Compact `shape_spec("arrow_flush", head_length = 1.8)` pointing strictly in transcriptional direction (`5' → 3'`).
- **Replication origins (`ori`, `f1 ori`, `ColE1`):** Warm amber (`#D59B17`) curved arrows or blocks distinguishing maintenance elements from coding inserts.
- **Unstranded tags, MCS, & poly(A) signals:** Flat curved `shape = "block"` bars so readers never falsely infer transcriptional direction where none was annotated.
- **Point motifs (`RBS`, cleavage marks, single-base SNPs):** Compact `geom_site(shape = "diamond")` markers anchored directly on exact nucleotide coordinates (`1..L`).

## Diagnosing invisible features on dense plasmids {#invisible-features}

When a newly imported `12 bp` RBS or `20 bp` operator seems to disappear on a `5,400 bp` vector, check its angular span (`12 / 5400 × 360° ≈ 0.8°`)—at normal screen size, a `0.8°` curved wedge is barely wider than one pixel stroke! Rather than artificially inflating its `start`/`end` coordinates (which corrupts scientific truth!), switch tiny regulatory motifs onto **`geom_site(shape = "diamond", size = 2.8)`** anchored at the feature midpoint (or use `shape_spec("arrow_flush", head_length = 2.0)` so the crisp arrowhead remains legible without lying about true base span!).

## Comparing `collision = "shape"` versus span-based packing in `position_lanes()` {#collision-modes}

In `position_lanes()`, the `collision` parameter controls what geometry counts as an overlap when features are assigned to concentric lanes. The default `collision = "shape"` tests the actual drawn silhouette—including tapered arrowhead noses and subtle tip offsets—so a narrow arrow tip does not trigger an unnecessary lane jump when space remains clear. When you prefer strictly rectangular clearance bands around dense gene operons or regulatory cassettes, switching `collision` to span-based checking enforces conservative lane separation based on the full `[start, end]` interval. Pair that decision with explicit `padding` and `lane_gap` values measured in millimetres so tightly packed plasmids keep uniform white gaps across every export size.

## Controlling maximum radial stack depth with `max_lanes` and `order` {#max-lanes-order}

Highly annotated cloning vectors sometimes carry overlapping promoter variants, affinity tags, and multiple nested ORFs across a single `1 kb` locus. Without a ceiling, `position_lanes()` keeps allocating concentric lanes outward or inward until every feature sits alone, which can push inner features dangerously close to the center title. Setting `order = "priority"` alongside a sensible `priority` expression puts canonical full-length genes on the primary track, while `max_lanes` provides a hard guardrail during exploratory plotting so runaway annotation noise is caught early rather than silently shrinking the plasmid core.

## Choosing `position_lanes_strand()` when forward and reverse CDSs should stay split {#lanes-strand}

When teaching transcription polarity on a plasmid or phage, readers immediately benefit from seeing every `+` strand gene on one consistent side of the rail and every `-` strand gene on the opposite side. Rather than manually computing signed lane offsets by hand, use `position_lanes_strand()` directly. Its `neutral` and `bidirectional` arguments explicitly tell the packer where unstranded marks such as origins or selection notes belong, keeping strand semantics predictable even after filtering subsets of features.
