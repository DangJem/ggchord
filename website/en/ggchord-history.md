`ggchord` did not begin as a sprawling framework. It grew step by step out of real comparative genomics and molecular biology plotting problems — every major milestone answered a concrete frustration that researchers encounter when turning sequence tables into publication-ready figures.

## Stage 1 (v0.0.1 – v0.8): Starting from circular synteny {#origins-chord}

The very first releases focused on a deceptively simple goal: drawing **multi-sequence chord diagrams** with paired homology ribbons and separate gene annotation tables around a shared circle.

Early prototypes proved that separating sequence lengths, pairwise intervals, and gene tracks made figures dramatically easier to verify against raw BLAST and GFF3 outputs. Even at this stage, keeping true sequence lengths (`1..L`) rather than normalizing every sequence to a unit circle established the package's foundational rule: *never hide real biological scale*.

## Stage 2 (v0.9 – v0.12): True ggplot2 layer independence {#layer-era}

As users began layering multiple alignment sets, gene categories, and sequence labels onto the same canvas, single-function wrappers quickly became rigid. In **v0.9.0**, `ggchord` rebuilt its public interface around **independent `ggplot2`-style layers**:

- Sequence backbones, features, links, and labels each became standalone `geom_*()` layers holding their own data, mappings, and visual parameters.
- Multiple layers of the same kind could coexist freely on one plot without overwriting each other.
- Standard `ggplot2` scales, legends, and themes began taking over visual encoding, freeing geometries to focus purely on contours.

## Stage 3 (v0.13 – v0.17): Plasmids, collinearity & quantitative tracks {#multi-scale}

Real genomics workflows rarely stop at circular chord overviews. Between **v0.13** and **v0.17**, `ggchord` expanded along three core scientific axes:

- **Single-sequence circular maps (`coord_circular()`):** Dedicated plasmid layouts supporting features that wrap smoothly across the circular origin, directional primers, interbase restriction cuts, inward lane packing, and non-overlapping exterior callout columns with elbow leaders.
- **Collinear synteny (`coord_collinear()`):** Parallel straight-ruler views for comparing gene order, inversions, and local rearrangements across genomes.
- **Quantitative tracks (`layout_track()`, `add_track()`, `geom_track_*()`):** Overlaying GC content, coverage depth, bar counts, areas, and heat tiles along sequence paths while keeping physical track thickness (mm) independent from numerical Y domains.

## Stage 4 (v0.18 – v0.29): Bridging macro genomes down to single letters {#macro-to-micro}

The next wave connected genome-scale structure all the way down to base-pair resolution:

- **Spokes & Sankey views:** Outward radiating rulers (`coord_spokes()`) for hub-and-partner comparisons and mirrored two-bank layouts (`coord_sankey()`) for directed query-to-subject flow.
- **Alignment dot plots (`coord_dotplot()`):** Two-axis matrices uniting exact k-mer word-match clouds with local HSP segments so slopes immediately reveal inversions, translocations, and duplications.
- **Character & alignment grids (`coord_grid()`):** Discrete residue matrices distinguishing unaligned sequence grids from true multiple sequence alignments — preserving gaps (`pos = NA`), consensus voting, and information-content sequence logos.
- **Multi-view Fusion (`ggchord_fusion()`):** Linking independently scaled panels (for instance, a four-genome overview → a collinear gene cluster → a 60 bp residue window) through genuine source-interval connectors.

## Stage 5 (v0.50.0, current): Unified layered engine & clean grammar {#v050-architecture}

Years of organic growth also accumulated overlapping helpers, implicit column guessing, and inconsistent naming across coordinates. Rather than carrying permanent legacy debt, **v0.50.0** performed a clean, deliberate architectural unification:

- **Zero implicit column guessing:** Every layer maps its structural and visual roles explicitly via `aes()`, freeing original data-frame column names and matching modern `ggplot2` expectations.
- **Seven unified coordinates + Fusion:** Chord, Collinear, Spokes, Sankey, Circular, Dotplot, and Grid share one consistent build, measurement, diagnostic, and coordinate-query pipeline.
- **New comparative capabilities:** Concentric **multi-ring circular comparisons** (`coord_circular(rings = "groups")` + `layout_ring()`), **double-stranded paired tracks** (`layout_pair()` with antiparallel 5′/3′ polarity annotations), **shared sequence grouping** (`seq_groups()`), and unified **shape specifications** (`shape_spec()` + `shape_part()`).
- **Predictable physical layout & scoped scales:** Strict millimetre clearance checks, explicit `scale_for()` targeting for tracks and layers, and single-evaluation rendering snapshots so measuring, exporting, and saving produce identical layouts.

## Milestone overview {#timeline}

| Era | Version | Defining leap |
| --- | --- | --- |
| **Prototype** | v0.0.1 – v0.8 | Multi-sequence chord ribbons with true sequence lengths and separate gene tables. |
| **Layered grammar** | v0.9 – v0.12 | Independent `ggplot2` layers, composable geoms, and standard scales/themes. |
| **Multi-domain** | v0.13 – v0.17 | Single-ring plasmid maps, collinear synteny rows, and quantitative tracks. |
| **Multi-scale** | v0.18 – v0.29 | Spokes, Sankey, HSP/k-mer dot plots, alignment grids, and multi-panel Fusion. |
| **Unified architecture** | **v0.50.0 (current)** | Explicit `aes()` mappings, unified layered engine, multi-ring circles, paired strands, and physical clearance guarantees. |

> **Coming from v0.29.0 or earlier?** Because v0.50.0 is an intentional clean-break refactor, check [Current documentation & compatibility](migration.md) if you need to look up archived v0.29.0 references.

Continue to [Eight views & visual vocabulary](visual-vocabulary.md) to learn how to read every mark and pick the best view for your data.
