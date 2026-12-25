Ribbons show *where* two genomes align; **annotations** show *what* lives inside and beside those homologous regions. On a `coord_spokes()` star, every coding sequence (`geom_gene()`), broad genomic island (`geom_seq_region()`), and point marker (`geom_site()`) inherits the exact same linear `1..L` ruler as the spoke backbone—meaning arrows never distort into awkward curved crescents, and physical clearances measured in **millimetres (`mm`)** stay consistent regardless of sequence length or spoke angle.

## Separate plus- and minus-strand CDS arrows with `position_lanes_strand()` {#genes}

When both forward (`+`) and reverse (`-`) coding sequences sit directly on the same spoke line, overlapping arrowheads quickly obscure gene order and transcriptional polarity. Passing **`position = position_lanes_strand(clearance = 2.0, lane_gap = 1.2)`** inside `geom_gene()` automatically pushes plus-strand genes to one side of the spoke backbone and minus-strand genes to the opposite side, keeping a crisp physical gap between the backbone stroke and the first annotation lane:

{{example:spokes-gene-lanes}}

Read three practical geometric properties straight off this minimal star:

1. **Both clearance and lane separation use physical `mm`:** Setting `clearance = 2.0` leaves a clean `2 mm` corridor beside every spoke backbone so arrows never touch axis ticks or backbone outlines. Setting `lane_gap = 1.2` ensures that when two overlapping genes on the same strand stack outward into a second lane, readers see a crisp white margin between adjacent CDS bodies.
2. **Arrowhead direction encodes biological strand honestly:** Follow each spoke's coordinate direction from `pos = 1` outward toward `pos = L`. Red `+` arrows point in the increasing coordinate direction (`start → end`), while blue `-` arrows point opposite (`end → start`). If you later flip spoke **B** with `layout_sequences(orientation = c(B = -1))`, both the backbone arrow *and* every gene arrow on **B** reverse in lockstep so transcriptional polarity stays scientifically accurate.
3. **Pairing with `scale_fill_strand()` standardizes polarity colours:** Instead of typing ad-hoc hex values on every figure, `scale_fill_strand(name = "Strand")` supplies consistent, publication-tested colours for `+`, `-`, and unstranded (`.`) entries—matching the exact visual language used across chord rings, collinear synteny stacks, and plasmid maps throughout `ggchord`.

Notice also the subtle difference between **`position_lanes_strand()`** (which automatically groups genes by strand and stacks overlapping neighbours outward) and **`position_offset()`** (which lets you write an explicit signed `mm` formula such as `~ case_when(strand == "+" ~ -2.25, strand == "-" ~ 2.25, TRUE ~ 0)`, as used in the four-genome flagship case when exact symmetrical band placement is preferred). Choose `position_lanes_strand()` whenever genes can overlap on the same strand; reserve fixed `position_offset()` formulas for curated non-overlapping sets where you want millimeter-exact symmetry.

## Layer broad intervals and clustered point sites without collisions {#regions-sites}

Real genomic figures rarely annotate only CDS arrows. You often want a soft translucent backdrop highlighting a **pathogenicity island, prophage cassette, or resistance cluster** (`geom_seq_region()`), overlaid with **discrete SNP variants, catalytic residues, or motif hits** (`geom_site()`) that might sit just `2 bp` apart along a `100 bp` ruler (`pos = 40, 42, 44`). Left untreated, three closely spaced diamonds stack into a single illegible blob. Combining `geom_seq_region(..., thickness = 10, alpha = 0.22)` with `geom_site(..., position = position_spread(side = "positive", max_displacement = 22, padding = 0.6))` solves both tasks cleanly in one pass:

{{example:spokes-regions-sites}}

Verify four layers of careful craftsmanship visible on spoke **A** and spoke **B**:

- **Layer order lets translucent regions sit behind backbones:** Drawing `geom_seq_region()` *first* (before `geom_seq_arrow()`) wraps the `25..65` `Island` highlight softly around spoke **A** without dulling the crisp dark backbone line or the tick marks running through it.
- **Physical width scales symmetrically around the spoke:** Because `thickness = 10` is specified in `mm`, the shaded island spans `5 mm` to each flank of the backbone on any export canvas.
- **Clustered SNPs fan out along clear leader stems:** At `pos = 40, 42, 44` on **A**, `position_spread()` keeps each diamond's stem anchored strictly to its **exact true coordinate** on the ruler while spreading the diamond heads neatly outward on the `"positive"` flank (`padding = 0.6 mm`) so all three SNPs remain individually countable—never dropping or merging records silently.
- **Isolated sites stay directly on the backbone:** On spoke **B**, the lone `Motif` diamond at `pos = 50` experiences zero crowding, so `position_spread()` leaves it seated right on the coordinate line with zero needless displacement.

Remember that **`max_displacement = 22`** caps how far crowded diamonds are permitted to travel away from the spoke (`mm`). On a compact figure with tight wedges between adjacent spokes, lower `max_displacement` to `10–14 mm` if an outer SNP fan starts approaching a neighbouring spoke's annotation lane.

## Controlling annotation side against tracks and dominant ribbons {#sides}

On any spokes plot, three elements compete for the two flanks (`"positive"` and `"negative"`) of every spoke: **primary coordinate ticks**, **CDS gene arrows**, and **quantitative tracks (`layout_track()`)**. Planning which element owns which flank up front eliminates nearly all visual clutter before writing a single label layer:

| Spoke flank plan | When it shines best | Key parameters to pair |
| --- | --- | --- |
| Ribbons on open wedge, genes split symmetrically across both flanks | Sparse `2–3` phage comparison with `<= 15` CDSs per spoke | `position_lanes_strand(clearance = 2.0)` + `geom_link_ribbon(avoid = "smooth")` |
| Genes on `"positive"`, axis ticks on `"negative"` | Annotated single-strand or dense viral loci | `position_lanes_strand(side = "positive")` + `guide_seq_axis(side = "negative")` |
| Quantitative track on `"positive"`, region band behind backbone, SNPs on `"negative"` | Resistance island + GC% or depth profiling | `layout_track(side = "positive")` + `position_spread(side = "negative")` |
| Symmetrical fixed CDS offset flanking thin backbone | Publication flagship figures with tuned callouts | `geom_gene(position = position_offset(~ case_when(...)))` + `geom_gene_label()` |

## Preserving scientific identity with `feature_id` and `id` {#keys}

Whenever you plan to attach labels (`geom_gene_label()` in `3.4.8`), isolate a discrete strand scale (`scale_for(..., layers = "genes")`), or inspect coordinates programmatically (`diagnose_ggchord()` in `3.4.11`), give every `geom_gene()` layer two clean identifiers right away:

1. **Layer identifier (`id = "genes"`):** Gives downstream `scale_for()` and `geom_gene_label(layer = "genes")` a unique, unambiguous handle so adding a second annotation layer later (such as `id = "trnas"` or `id = "repeats"`) never causes collisions or overrides.
2. **Entity key (`feature_id = ...`):** Maps a stable row key (`paste(seq_id, start, end, strand, sep = "/")` or an accession locus tag) inside `aes()`. That lets label layers bind exclusively to a curated subset of genes without relying on row numbers that break the moment you filter or sort your data frame.

## Troubleshooting gene lanes, island bands, and crowded sites {#features-troubleshoot}

- **Two neighbouring CDS arrows still touch even after calling `position_lanes_strand()`:** Increase `lane_gap` from `1.2` to `2.0` (`mm`) or reduce gene `thickness` slightly so stacked lanes retain clear white breathing room.
- **Island highlight hides axis ticks or backbone arrowheads:** Move `geom_seq_region()` *above* `geom_seq_arrow()` in the `+` chain so translucent bands paint behind the dark ruler and arrows.
- **Closely spaced SNP diamonds overlap despite `position_spread()`:** Verify that `padding` (`mm`) is positive (e.g. `0.6–1.0`) and that `max_displacement` (`mm`) is large enough to accommodate the full cluster width—remember a `3`-marker cluster with `2.8 mm` diamonds needs at least `10–14 mm` of spread envelope.
- **Plus-strand arrow points *inward* toward the hub on one spoke:** Check whether that spoke has `layout_sequences(orientation = -1)`. Reversing display direction legitimately turns `pos = 1 → L` (and therefore `+`-strand arrows) inward toward the center while keeping source tick coordinates intact.
- **Legend unexpectedly merges strand colours with ribbon identity colours:** Assign `id = "genes"` to `geom_gene()` and `id = "hits"` to `geom_link_ribbon()`, then wrap both fill scales in `scale_for(..., layers = ...)` so each layer owns an independent legend.

## Filtering overlapping features transparently before annotation {#feature-filtering}

On dense phage or bacterial assemblies (`50–200` CDS entries along a single `60 kb` spoke), drawing every tiny `120 bp` hypothetical ORF creates visual static along both flanks without clarifying conserved module structure. Filter strictly for presentation inside `dplyr`—for example, `genes |> filter((end - start + 1) >= 1200)` as shown in `spokes-intermediate`—and note that threshold clearly in your figure caption. Keep the **complete, unfiltered `genes` table** intact inside a separate object whenever reporting total coding sequence counts, gene density, or coverage tracks (`stat = "coverage"`), so your visual simplification never skews reported genomic statistics.

## Distinguishing `geom_gene()` arrows from `geom_seq_region()` bands {#gene-vs-region}

Both `geom_gene()` and `geom_seq_region()` consume ascending 1-based closed intervals (`seq_id`, `start`, `end`), yet they communicate fundamentally different biological objects. Use **`geom_gene()`** whenever directional strand polarity (`+`/`-`) matters—open reading frames, tRNAs, transposases, or operon cassettes—because pointed arrowheads encode transcriptional orientation explicitly along the spoke axis. Use **`geom_seq_region()`** for non-directional or composite spans—genomic islands, GC-skew troughs, prophage coordinates, repeat arrays, or amplicon primers' spanned region—where flat translucent bands sit naturally *behind* both the backbone stroke and individual CDS arrows without competing for arrowhead attention.

## Tuning `position_lanes_strand()` symmetry on rotated spokes {#lane-symmetry}

Remember that `"positive"` and `"negative"` rotate strictly with each spoke's local coordinate frame. On a spoke pointing straight up (`0°`), `+`-strand genes ride comfortably along the left flank while `-`-strand genes ride along the right flank. Once a spoke sits horizontally at `90°` or flipped inward (`orientation = -1`), those same two sides swap screen positions cleanly while staying biologically consistent relative to the spoke's `1 → L` axis. Always preview the full rendered star after changing `start_angle` or `orientation` so outer tip labels and axis ticks sit clear of the taller stacked lane!
