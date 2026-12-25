Flat horizontal rulers make `coord_collinear()` the natural home for ggchord's richest biological annotation layouts. Beyond basic strand-separated CDS arrows (`position_lanes_strand()`), linear rows shine when aligning **multi-exon transcript isoforms**, **six reading frames**, **nested protein domains anchored directly onto parent genes**, and **combined primers, background regions, and crowded point sites**.

## Keep exons of each transcript aligned on one lane {#transcripts}

When illustrating alternative splicing or multi-exon gene models, automatic lane packing would mix exons from different isoforms together. Passing **`position_lanes_transcript(unit = "tx", side = "positive", clearance = 2, lane_gap = 1.8)`** keeps every exon belonging to `"tx_1"` strictly aligned on lane 1 and every exon belonging to `"tx_2"` aligned on lane 2:

{{example:collinear-lane-transcripts}}

Notice how cleanly the cassette-exon length shift (`40–62` in `tx_1` versus `52–68` in `tx_2`) jumps off the page because both isoforms share identical nucleotide tick marks directly underneath. When a gene encodes five or six splicing isoforms, trim `clearance` and `lane_gap` slightly to `1.2–1.5 mm` and leave ample row `gap` above the backbone so every exon track remains crisp and legible.

## Separate all six reading frames with `position_lanes_frame()` {#frames}

When auditing overlapping viral ORFs, frameshifts, or prokaryotic dual-coding genes, **`position_lanes_frame(frame = "frame", clearance = 2, lane_gap = 1.2)`** assigns each frame (`1, 2, 3, -1, -2, -3`) to its own predictable horizontal track above or below the backbone:

{{example:collinear-lane-frames}}

Because every reading frame occupies a dedicated physical millimetre lane, readers can inspect overlapping coding regions across both strands without guessing which lane belongs to which frame. When auditing potential frameshifts inside long genomes, adjacent same-strand arrows that break cleanly and resume in another frame reveal sequencing indels or programmed ribosomal frameshifts immediately.

## Anchor nested domains onto solved gene arrows with `position_follow()` {#follow-domains}

Sometimes one layer decorates another—such as Pfam domains, active-site boxes, or transmembrane segments residing *inside* protein-coding arrows. Hard-coding manual Y offsets breaks the instant a gene shifts lanes.

Instead, give the parent gene layer an explicit **`id = "genes"`** and **`feature_id`**, then attach **`position = position_follow(layer = "genes", by = "feature_id")`** to the child `geom_feature()` layer:

{{example:collinear-follow-domains}}

Verify all three arrows (`g1`, `g2`, `g3`): `ATPase` and `Catalytic` ride cleanly inside the plus-strand genes above the backbone, while `HTH` rides automatically inside the minus-strand gene below the backbone—even after `position_lanes_strand()` moves `g2` to the opposite side!

With that binding in place, even when an extra overlapping gene pushes a homolog up to lane 2 on one strain, `position_follow()` carries every nested domain right along with its parent arrow automatically.

## Combine background regions, primers, and spread point sites {#primers-sites}

One linear panel can mix multiple distinct annotation families cleanly without merging tables:

- **`geom_seq_region()`** washes a translucent background band across a target amplicon or pathogenicity island (`28–88`).
- **`geom_primer()`** renders slim forward and reverse oligonucleotide arrows separated cleanly by `position_lanes_strand()`.
- **`geom_site()`** marks single-base positions (`pos`), and **`position_spread(side = "positive", max_displacement = 24, padding = 0.6)`** fans tightly clustered SNPs (`48, 50, 52`) outward along neat stems without changing their recorded coordinates:

{{example:collinear-primers-regions-sites}}

Layer order matters visually here: always draw `geom_seq_region()` **before** `geom_seq_arrow()` (as a translucent background wash) and draw `geom_primer()` and `geom_site()` **after** the backbone so arrowheads and SNP diamonds remain razor-sharp on top.

## Checking `feature_id`, strand normalization, and window ownership {#feature-contracts}

When bringing external GFF3, GenBank, or domain prediction tables into a linear plot, three quick checks prevent almost every hidden binding bug:

- **Normalize strand symbols:** Convert `1`/`-1`, `"forward"`/`"reverse"`, or `NA` cleanly into canonical `"+"`, `"-"`, and `"."` (`read_gff3()` does this automatically). Leave unstranded repeats or regulatory blocks as `"."` so arrows never imply false transcriptional polarity.
- **Keep `feature_id` unique across layers:** Both `position_follow()` and `geom_gene_label()` match parent and child records strictly by `feature_id`. Build deterministic keys from GFF3 `ID` tags or `paste(seq_id, start, end, strand, sep = "_")` so two `"hypothetical protein"` rows never swap domains or callouts.
- **Include `instance_id` on repeated windows:** Whenever a reference appears multiple times in `windows`, map `instance_id` on both parent genes and child layers to eliminate ambiguity errors.

## Complete collinear stacking strategy reference {#feature-reference}

| Helper function | Key argument | Best biological use case |
| --- | --- | --- |
| `position_lanes_strand()` | `clearance`, `lane_gap` | Separate plus-strand (above) and minus-strand (below) CDS |
| `position_lanes()` | `side`, `order`, `priority` | Pack overlapping same-side intervals into fewest lanes |
| `position_lanes_group()` | `by`, `side` | Group related annotations (e.g. Core vs. Mobile) into contiguous bands |
| `position_lanes_transcript()` | `unit` | Keep exons of each transcript isoform locked on one horizontal row |
| `position_lanes_frame()` | `frame` | Lay out up to six reading frames (`+1..+3`, `-1..-3`) deterministically |
| `position_lanes_manual()` | `lane` | Obey explicit user-assigned integer lane indices |
| `position_follow()` | `layer`, `by`, `offset` | Ride child domains or marks directly on top of solved parent features |
| `position_spread()` | `side`, `max_displacement`, `padding` | Fan colliding single-base `geom_site()` marks along clean stems |

## Practical rules for clean physical lane spacing {#lane-rules}

1. **Physical millimetres decouple spacing from genome length:** `clearance = 2` and `lane_gap = 1.5` produce identical crisp whitespace whether your ruler spans `120 bp` or `120 kb`.
2. **Estimate total stack height when setting row `gap`:** Stacking `k` lanes on one side claims roughly `clearance + k * thickness + (k - 1) * lane_gap` millimetres vertically. Accounting for that sum up front lets you choose a comfortable `layout_sequences(gap = ...)` on the first try.
3. **Account for tick rulers living on the same side:** If `guide_seq_axis(side = "positive")` draws ticks above the backbone (`~3–4 mm` tall), set `clearance = 4`–`5` on your upper gene lane so coding arrows clear tick labels cleanly instead of crossing through digits.
4. **Never delete overlapping features just to avoid clutter:** Stacking preserves 100% of your biological annotations truthfully; when too many names compete visually, keep every arrow intact and subset only labels inside `geom_gene_label()` (covered in the next lesson).
5. **Respect `position_spread()` conflict diagnostics:** If too many SNPs cluster inside one tiny locus to fit within `max_displacement`, `ggchord` reports the exact crowding error rather than dropping variants silently—increase `max_displacement`, lower `padding`, or zoom in with a display window.

## Comparing `geom_gene()`, `geom_feature()`, `geom_primer()`, and `geom_seq_region()` {#layer-roles}

Every annotation geometry shares canonical `seq_id`, `start`, and `end` (or `pos` for `geom_site()`) yet brings distinct visual defaults calibrated for biological legibility: `geom_gene()` uses directional flush arrows (`"arrow_flush"`) tuned for CDS coding maps; `geom_feature()` defaults to clean blocks suited for domains, cassettes, and repeats (customizable via `shape_spec()`); `geom_primer()` draws slim directional oligo arrows sized cleanly beside nucleotide residues; `geom_seq_region()` lays translucent background highlight bands behind entire operons or prophage insertions; and `geom_site()` places crisp point markers (`"diamond"`, `"tick"`, `"circle"`) at single bases or residues without fabricating fake `1 bp` intervals. Giving each functional annotation layer a unique `id` keeps downstream labels, `position_follow()`, and `scale_for()` safely isolated when layers change.

## Troubleshooting lane overlaps and manual overrides {#lane-troubleshoot}

- **Gene arrows collide with backbone ticks:** Raise `clearance` inside `position_lanes_strand()` or `position_lanes_transcript()` from `2` to `4.5 mm` when ticks sit on the same `side`.
- **Two unrelated genes swap domains inside `position_follow()`:** Verify `feature_id` values are unique across every row of the parent `geom_gene()` table—duplicate placeholder strings break deterministic matching immediately.
- **Need exact custom lane indices for a figure:** Switch to `position_lanes_manual(lane = "my_lane")` with explicit integer lane numbers (`1, 2, ...` above or below the axis) when editorial symmetry matters more than minimal lane count.
- **Keep annotation heights proportional to row spacing:** Whenever adding a second or third stacked feature lane, double-check total vertical height against `layout_sequences(gap = ...)` so arrows never brush neighbouring ribbons or sequence rulers on adjacent rows.
