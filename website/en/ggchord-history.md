`ggchord` was not designed on a whiteboard all at once. Each major version emerged from a concrete bottleneck encountered while turning real sequencing tables into publication figures — until `v0.50.0` stepped back and unified the entire architecture into one clean layered engine.

<figure class="concept-diagram">
![Architectural evolution of ggchord from early chord diagrams to the unified v0.50.0 engine](../assets/diagrams/diagram-evolution-roadmap.png)
<figcaption>Five architectural generations of ggchord, from single-view circular chord scripts to the clean-break v0.50.0 multi-scale engine.</figcaption>
</figure>

## Generation 1 (v0.0.1 – v0.8): Starting from circular synteny {#origins-chord}

The earliest prototypes solved one focused problem: drawing multi-sequence **chord diagrams** in R without normalizing every genome to equal arc length. Keeping sequence lengths, gene intervals, and homology ribbons in separate tables — and refusing to discard true `1..L` lengths — set the scientific foundation that every later release preserved.

## Generation 2 (v0.9 – v0.12): Independent `ggplot2` layers {#layer-era}

Single-function wrappers quickly broke down as soon as figures needed two gene annotation sources, separate ribbon layers for adjacent vs. distant matches, or custom `ggplot2` legends. In `v0.9.0`, `ggchord` decomposed its API into independent `geom_*()` layers. Multiple layers of the same family could now coexist on one plot, while standard `ggplot2` scales and themes took over visual encoding.

## Generation 3 (v0.13 – v0.17): Plasmids, collinearity & quantitative tracks {#multi-scale}

Comparative work rarely ends at a global chord overview. Between `v0.13` and `v0.17`, `ggchord` expanded to cover everyday molecular biology and locus-level comparison:

- **Single-ring circular maps (`coord_circular()`):** full 360° plasmid rings with origin-wrapping features, directional primers, interbase restriction cuts, inward lane packing, and non-overlapping exterior callouts.
- **Collinear synteny (`coord_collinear()`):** parallel straight-ruler views for gene order, inversions, and shared axes.
- **Quantitative tracks (`layout_track()`, `geom_track_*()`):** GC%, coverage, bars, areas, and heat tiles whose physical band thickness in millimetres stays decoupled from their data Y-axis limits.

## Generation 4 (v0.18 – v0.29): Bridging whole genomes down to single letters {#macro-to-micro}

The next wave closed the gap between genome-scale structure and residue-level inspection:

- **Spokes & Sankey (`coord_spokes()`, `coord_sankey()`):** radiating hub-and-partner comparisons and mirrored query/subject flow banks.
- **Dot plots (`coord_dotplot()`):** two-axis matrices uniting k-mer word-match clouds with local HSP segments.
- **Character & alignment grids (`coord_grid()`):** discrete nucleotide and protein alignment matrices preserving honest gaps (`pos = NA`), consensus rows, and information-content sequence logos.
- **Multi-view Fusion (`ggchord_fusion()`):** composing independent coordinates into one figure linked by real source-interval bridges.

## Generation 5 (v0.50.0, current): Clean-break architectural unification {#v050-architecture}

Organic growth across twenty-nine minor releases also left behind uneven helper names, implicit column guessing, and coordinate-specific layout quirks. Rather than carrying permanent compatibility debt into `v1.0`, **`v0.50.0`** executed a deliberate clean-break unification:

- **One layered build & physical layout engine:** all seven coordinates and Fusion share a single declaration, measurement, diagnostic, and coordinate-query pipeline evaluated once at the exact target canvas size.
- **Zero implicit column guessing:** every layer maps its roles explicitly via `aes()`, freeing column names and eliminating silent mismatches.
- **New comparative structures:** concentric **multi-ring circular layouts** (`coord_circular(rings = "groups")` + `layout_ring()`), **double-stranded paired DNA views** (`layout_pair()`), shared **sequence grouping** (`seq_groups()`), **scoped scales** (`scale_for()`), and composable **shape specifications** (`shape_spec()` + `shape_part()`).

| Era | Versions | Defining architectural step |
| --- | --- | --- |
| **Chord roots** | v0.0.1 – v0.8 | Multi-sequence chord ribbons on true `1..L` biological lengths. |
| **Layered grammar** | v0.9 – v0.12 | Independent `ggplot2` `geom_*()` layers, standard scales and themes. |
| **Plasmids & tracks** | v0.13 – v0.17 | Single-ring plasmid maps, collinear rows, and mm-sized quantitative tracks. |
| **Macro to micro** | v0.18 – v0.29 | Spokes, Sankey, HSP/k-mer dot plots, alignment grids, and Fusion bridges. |
| **Unified engine** | **v0.50.0 (current)** | Explicit `aes()`, unified physical solver, multi-ring circles, paired strands, `seq_groups()`, and `scale_for()`. |

> **Upgrading from v0.29.0 or earlier?** Because `v0.50.0` is an intentional breaking redesign, see [Current documentation & compatibility](migration.md) for archived `v0.29.0` references.

Finish this introduction with the story behind our emblem in [The ggchord logo: Where Sequences Converge](logo-story.md).
