Once ribbons establish which sequences share homology, the next biological question is *what sits inside those regions*: coding genes, operons, regulatory elements, mobile cassettes, or point mutations. In `ggchord`, every annotation family owns an independent layer—`geom_gene()`, `geom_feature()`, `geom_primer()`, `geom_seq_region()`, and `geom_site()`—so you can stack multiple annotation tables onto the same chord circle without merging data frames or letting one layer overwrite another.

Because real genomes routinely pack overlapping plus- and minus-strand genes onto the same base positions, this lesson also covers physical millimetre lane stacking (`position_lanes_strand()`, `position_lanes()`, `position_lanes_group()`, and `position_spread()`), custom multi-part shapes via `shape_spec()`, and a complete intermediate plot across three real bacteriophages.

## Separate overlapping plus- and minus-strand genes {#lanes}

Every interval feature provides `seq_id`, ascending closed bounds (`start <= end`), and its biological `strand` (`"+"`, `"-"`, or `"."`). In the example below, sequence **A** carries a plus-strand gene at `60–75 bp` overlapping a minus-strand gene at `65–80 bp` over bases `65–75`.

Adding `position = position_lanes_strand()` moves plus-strand arrows onto the `"positive"` (outer) side and minus-strand arrows onto the `"negative"` (inner) side in physical millimetres—while keeping every base coordinate aligned radially with its exact tick:

{{example:chord-gene-lanes}}

Notice how cleanly `position_lanes_strand()` separates the two biological strands without shifting either feature left or right along the arc. Because lane clearances are measured in millimetres (`clearance = 1`, `lane_gap = 1`), overlapping genes stay neatly parted across any canvas size without manually inventing numeric offsets.

## Compare automatic lanes against grouped lanes {#lane-strategies}

When several features overlap on the **same** side of the backbone, choose the stacking policy that matches your biological story:

- **`position_lanes(side = "negative")`**: packs overlapping intervals into the fewest available lanes automatically, starting closest to the backbone (`order = "source"` or `"priority"` with a `priority` expression so long genes stay nearest the ruler).
- **`position_lanes_group(by = "grp", side = "negative")`**: partitions lanes into contiguous category bands (here `"Core"` versus `"Mobile"`), keeping related elements grouped together visually even when their coordinates do not overlap.
- Other specialized helpers share the same interface: `position_lanes_manual(lane = ...)` obeys explicit integer lane numbers, `position_lanes_transcript(unit = ...)` keeps exons of each transcript aligned on one row, `position_lanes_frame(frame = ...)` lays out six reading frames, and `position_follow(layer = ...)` anchors domain marks directly onto a target feature layer.

Compare automatic packing (**left**) against category-grouped lanes (**right**) on the exact same six overlapping intervals:

{{example:chord-lane-strategies}}

Watch how `position_lanes_group()` turns the six arrows into two immediately readable visual bands: readers can instantly scan all `"Core"` genes on one band and all `"Mobile"` elements on the other, rather than tracing colours back and forth between mixed lanes.

## Highlight regions and spread crowded point sites {#regions-sites}

Not every biological annotation is a directional arrow. Use **`geom_seq_region()`** to wash translucent background bands behind broad loci (such as pathogenicity islands or prophage insertions), and **`geom_site()`** to mark exact single-base positions (`pos`) such as SNPs, catalytic residues, or regulatory motifs.

When several point sites sit only a few bases apart (`30, 32, 34, 36 bp` below), their markers would collide if drawn directly on the arc. Adding **`position_spread(side = "positive", max_displacement = 16, padding = 0.8)`** fans those four SNP diamonds radially outward along clean stems while leaving every recorded `pos` completely unchanged:

{{example:chord-regions-sites}}

Notice how the isolated `Motif` diamond at `52 bp` stays close to the backbone while the four tightly clustered SNPs fan smoothly outward without overlapping. If a dataset contains so many nearby sites that no legal placement fits inside `max_displacement`, `ggchord` reports the exact crowding conflict instead of silently dropping observations.

## Style multi-part feature profiles with `shape_spec()` {#custom-shapes}

Built-in presets like `"arrow_flush"`, `"arrow"`, `"block"`, `"diamond"`, and `"tick"` handle most annotations cleanly. When you want custom proportions or distinct colours for a feature's body and arrowhead—and still want that contour to **bend naturally along circular arcs**—build a reusable profile with **`shape_spec()`**:

{{example:chord-custom-shapes}}

Here `shape_spec(name = "arrow_flush", head_length = 3.2, body_fill = "#2A837C", head_fill = "#D59B17")` gives every feature a longer `3.2 mm` gold arrowhead joined cleanly to a teal body. Notice that `head_length` is specified in physical millimetres, so arrowheads stay crisp and consistent even when comparing a short regulatory box beside a long coding sequence.

## Choosing the right feature layer and stacking helper {#feature-reference}

Every annotation geometry in `ggchord` accepts the same canonical coordinates (`seq_id`, `start`, `end`, optional `strand`, or `pos` for single points) and shares the physical millimetre lane system. Picking the most semantically honest layer keeps both your code and default visual presets clear:

| Layer | Canonical position | Default visual role | Typical biological objects |
| --- | --- | --- | --- |
| `geom_gene()` | `start`, `end`, `strand` | Flush directional arrow (`shape = "arrow_flush"`) | CDS, tRNA, operons, ORFs |
| `geom_feature()` | `start`, `end`, optional `strand` | Neutral interval mark (`block`, `arrow`, custom `shape_spec`) | Promoters, repeats, protein domains, cassettes |
| `geom_primer()` | `start`, `end`, `strand` | Slim directional primer arrow | PCR primers, sequencing oligos, probe bindings |
| `geom_seq_region()` | `start`, `end` | Translucent background highlight band | Pathogenicity islands, prophages, GC blocks |
| `geom_site()` | `pos` (single base/residue) | Point marker (`diamond`, `tick`, `circle`) | SNPs, restriction sites, active-site residues |

### Stacking strategy decision guide

- Use **`position_lanes_strand()`** whenever plus- and minus-strand genes coexist and you want instant strand separation across the backbone (`"+"` outside, `"-"` inside).
- Use **`position_lanes(side = ...)`** when all annotations share one side and you want compact, overlap-free packing in minimal radial space. Add `order = "priority"` with a `priority` expression (such as `end - start`) so major structural genes sit closest to the ruler.
- Use **`position_lanes_group(by = ...)`** when visual grouping by biological role (`"Core"` vs `"Mobile"`, `"Structural"` vs `"Replication"`) matters more than minimizing lane count.
- Use **`position_spread(side = ..., max_displacement = ...)`** exclusively for point layers (`geom_site()`) where nearby positions collide radially without having interval width.
- Assign a unique **`id`** to any feature layer you plan to label or annotate with nested marks: both `geom_gene_label(..., layer = "genes")` and `position_follow(layer = "genes")` look up the resolved lane position strictly by `id` and `feature_id`, guaranteeing that labels and protein domains follow genes accurately even after lanes shift or windows reorder.

### How `clearance`, `lane_gap`, and `width` work in physical units

All lane spacing parameters are expressed in **physical millimetres** rather than genomic bases or data units. A gene layer with `width = 2.4` and `position = position_lanes_strand(clearance = 1.5, lane_gap = 1.0)` reserves `1.5 mm` between the backbone edge and the first arrow, gives each arrow `2.4 mm` of radial thickness, and separates stacked lanes by `1.0 mm`. When outer ticks sit on `side = "positive"`, increase `clearance` slightly (for example `4–5 mm`) so the first lane of plus-strand genes sits neatly outside the tick labels instead of crossing through them.

### Understanding `feature_id`, strand normalization, and partial shapes

When reading GFF3 or GenBank annotations for a chord diagram, two quiet data issues often cause unexpected arrows or missing labels:

- **Unnormalized strand symbols:** Some external tables record forward and reverse strands as `1`/`-1`, `"forward"`/`"reverse"`, or `NA`. Convert them cleanly to canonical `"+"`, `"-"`, and `"."` before plotting (using `read_gff3()` does this automatically). Leave unstranded features such as tandem repeats or CpG islands as `"."` so `position_lanes_strand()` places them neutrally without implying transcription direction.
- **Duplicate `feature_id` across isoforms or windows:** Every row that participates in label binding or `position_follow()` needs a unique key. If a plot shows two windows of the same sequence (`instance_id`), combine `(instance_id, feature_id)` or keep `instance_id` mapped in both the parent gene layer and the child label or domain layer.

## Intermediate walkthrough: three real phage genomes {#compare}

Now combine backbone ordering, stranded gene lanes, translucent identity ribbons, tangent sequence labels, and scoped fill scales into a realistic plot using three complete bacteriophage genomes from `genome_comparison_example` (`MT108731.1`, `MT118296.1`, and `OQ646790.1`):

{{example:chord-intermediate}}

Follow the four key engineering decisions that keep this real-data figure crisp:

1. **Filter cleanly before plotting:** Using `dplyr::filter()`, retain longer CDS (`>= 1200 bp`) and strong BLAST alignments (`identity_pct >= 85`) so the overview emphasizes conserved macro-architecture.
2. **Layer order:** Draw `geom_link_ribbon()` first, then `geom_seq_arrow()`, then `geom_gene()` with `position_lanes_strand()`, so arrows and coding intervals always sit sharply on top of ribbons.
3. **Give each filled layer an explicit `id` and scoped scale:** Naming `id = "hits"` and `id = "genes"` lets two `scale_for()` calls keep continuous identity shading (`scale_fill_identity_pct()`) completely separate from discrete strand fill (`scale_fill_strand()`).
4. **Orient labels tangentially and fit margins:** `label_layout_fixed(orientation = "tangent", offset = 5)` curves each accession name neatly alongside its arc, and `coord_chord(fit = "labels")` guarantees nothing clips at the panel border.

Every single mechanism used here scales directly up to four or more genomes, denser annotation sets, and publication-grade elbow-leader callouts covered in the next lesson.
