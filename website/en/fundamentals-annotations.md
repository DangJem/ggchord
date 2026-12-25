Real genomes pack overlapping open reading frames, antisense transcripts, and closely spaced markers along the same coordinates. Rather than nudging base coordinates (which would falsify genomic positions), `ggchord` separates visual bodies in **millimetres perpendicular to the backbone** and binds labels explicitly to their parent feature layer.

## Separate overlapping features with `position_*()` {#lanes}

Every feature layer (`geom_gene()`, `geom_feature()`, `geom_primer()`, `geom_site()`) accepts a `position` policy that offsets glyphs cleanly in millimetres while keeping `start..end` exact:

| Position helper | When to use it | Key control argument / aesthetic |
| --- | --- | --- |
| `position_lanes()` | Automatically pack overlapping intervals into non-colliding lanes on one side | Optional `lane` or `priority` argument |
| `position_lanes_strand()` | Place `+` strand features on the positive side and `-` strand features on the negative side | `strand` aesthetic |
| `position_lanes_group(by = ..., levels = ...)` | Stack features in distinct category bands (e.g. CDS vs. tRNA) | `by` column or formula |
| `position_lanes_manual(lane = ...)` | Assign explicit 1-based lane numbers (leaving empty lanes if desired) | `lane` column or formula |
| `position_offset(offset = ...)` | Shift an entire layer, named sequences, or per-unit rows by a signed mm offset | Scalar, named vector, or `offset` column/formula |
| `position_follow(layer = "...")` | Follow the resolved lane of an already-placed named layer | Matching `feature_id` |

## Bind labels cleanly with `id`, `layer`, and `feature_id` {#label-binding}

Labels (`geom_gene_label()`, `geom_feature_label()`, `geom_primer_label()`, `geom_cuts_label()`) anchor to the **final resolved position** of their parent shapes — including lane offsets and circular curvature. To guarantee unambiguous binding:

1. Give the parent geometry layer a short explicit name via **`id = "genes"`** (when there is only one compatible layer, `layer = auto_layer()` finds it automatically; once you add multiple feature layers, explicit `id` + `layer` prevents ambiguity).
2. Include a unique **`feature_id`** column when labelling a subset of features or matching across layers so each label binds to the exact right arrow.
3. Choose between **`label_repel()`** (automatic collision-free callouts with leader lines) and **`label_fixed()`** (fixed offset & orientation, ideal for sparse maps or custom editorial placement).

{{example:fundamentals-lanes-labels}}

Notice how `dnaA` and `dnaN` (both `+` strand, overlapping at `210–290`) automatically stack into two lanes above the backbone, `recF` and `gyrA` (`-` strand) move below the backbone, and `geom_gene_label()` follows every arrow's resolved lane automatically via `layer = "genes"`.

## Unified side vocabulary and flexible parameters {#sides-and-flex}

Across all coordinate systems, `side` uses one consistent canonical axis (`"positive"` / `"negative"`) plus readable geometric aliases:

| Canonical side | Horizontal `coord_collinear()` | Circular `coord_chord()` / `coord_circular()` | Vertical `coord_collinear(axis = "y")` |
| --- | --- | --- | --- |
| `"positive"` | `"above"` / `"top"` | `"outside"` | `"right"` |
| `"negative"` | `"below"` / `"bottom"` | `"inside"` | `"left"` |

Many physical arguments (`offset`, `thickness`, `width`, `radius`, `gap`) are **flexible parameters**: you may supply a single scalar (`offset = 4`), a vector named by `seq_id` (`offset = c(A = 4, B = -2)`), or for strand-aware feature layers a vector named by biological strand (`offset = c("+" = 3, "-" = -3)`).

> **Further reading in Data and operations:** See [Positions and labels](annotations.md), [Feature shapes with `shape_spec()`](feature-shapes.md), and [Flexible parameters](parameters.md).

Next: attach quantitative tracks, resolve multi-layer scale conflicts with `scale_for()`, and preview at exact physical dimensions in [Quantitative tracks, scoped scales and physical export](fundamentals-tracks-scales.md).
