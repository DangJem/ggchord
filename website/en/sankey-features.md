Once ribbons establish *where* two mirrored banks align, **annotations** tell readers *what* genes, genomic islands, and point variants live inside those matching blocks. Every annotation geometry—**`geom_gene()`**, **`geom_seq_region()`**, and **`geom_site()`**—maps directly onto the straight or gently curved linear `1..L` rulers of `coord_sankey()`, measuring every clearance, lane gap, and spread margin in **physical millimetres (`mm`)** so visuals remain consistent at any export width.

## Separate plus- and minus-strand CDS arrows with `position_lanes_strand()` {#genes}

Drawing forward (`+`) and reverse (`-`) coding sequences directly on top of a vertical spine hides transcriptional direction instantly. Adding **`position = position_lanes_strand(clearance = 2.0, lane_gap = 1.2)`** inside `geom_gene()` automatically moves plus-strand genes to one flank and minus-strand genes to the opposite flank on **both** mirrored banks, leaving clean physical space beside each backbone stroke:

{{example:sankey-gene-lanes}}

Read three practical details off this two-sequence Sankey layout:

1. **Both gaps use physical `mm`:** `clearance = 2.0` reserves a clean `2 mm` corridor between the dark backbone line and the inner gene lane so arrows never scrape tick strokes; `lane_gap = 1.2` separates overlapping features stacked outward into a second lane on the same strand.
2. **Arrowhead direction honours sequence orientation faithfully:** Red `+` arrows point downward along `1 → L` (`start → end`), while blue `-` arrows point upward (`end → start`). Flipping **B** via `layout_sequences(orientation = c(B = -1))` reverses **both** its backbone arrow and every gene arrow together in lockstep.
3. **Standardized polarity via `scale_fill_strand()`:** Using `scale_fill_strand(name = "Strand")` guarantees identical `+`, `-`, and `.` strand colours across Sankey, Chord, Collinear, Spokes, and Circular views across your entire paper.

Distinguish clearly when to choose **`position_lanes_strand()`** versus **`position_offset()`**: use `position_lanes_strand()` whenever overlapping CDSs can stack automatically on real GFF3 imports; reserve explicit formulas such as `position_offset(~ case_when(strand == "+" ~ 2.1, strand == "-" ~ -2.1, TRUE ~ 0))` (used in `case-sankey.R`) for curated non-overlapping sets where you want strict symmetrical placement.

## Layer broad genomic islands and crowded SNP sites cleanly {#regions-sites}

Comparative genomics figures frequently wrap translucent highlights around a **pathogenicity island, prophage cassette, or mobile element** (`geom_seq_region()`) while overlaying tightly clustered **SNP positions or motifs** (`geom_site()`, e.g., `pos = 40, 42, 44`). Combining `geom_seq_region(..., thickness = 10, alpha = 0.22)` behind the backbone with `geom_site(..., position = position_spread(side = "negative", max_displacement = 22, padding = 0.6))` keeps every single marker individually countable:

{{example:sankey-regions-sites}}

Trace four subtle details across **A** and **B** on both mirrored banks:

- **Layer order keeps ticks legible through regions:** Putting `geom_seq_region()` *before* `geom_seq_arrow()` paints the warm `Island` band (`25..65`) softly *behind* the dark backbone line and tick numbers rather than masking them.
- **Symmetrical physical band thickness:** `thickness = 10` (`mm`) extends `5 mm` to each flank regardless of whether **A** spans `100 bp` or `100,000 bp`.
- **Leader stems anchor crowded diamonds to exact true bases:** At `pos = 40, 42, 44` on **A**, `position_spread()` keeps every diamond stem locked strictly to its authentic ruler position while fanning the three diamond heads neatly outward on the `"negative"` flank (`padding = 0.6 mm`)—never dropping or merging overlapping records!
- **Uncrowded markers stay right on the backbone:** On **B**, the lone `Motif` diamond at `pos = 50` sits cleanly on the coordinate spine with zero unneeded offset.

## Choosing annotation side carefully in mirrored corridors {#sides}

In a mirrored `coord_sankey()` layout, remember that the **left column** has its open outer flank on **`"negative"`** (facing the left page margin), whereas the **right column** has its open outer flank on **`"positive"`** (facing the right page margin). Plan element placement accordingly:

| Element | Best flank on vertical `axis = "y"` | Key parameter |
| --- | --- | --- |
| Primary homology ribbons | Central corridor | `geom_link_ribbon(avoid = "smooth")` |
| Genomic island backdrop | Centered behind backbone | `geom_seq_region(thickness = 10, alpha = 0.22)` drawn first |
| Overlapping CDS annotations | Both flanks symmetrically | `position_lanes_strand(clearance = 2.0, lane_gap = 1.2)` |
| Clustered SNPs on query bank | Left outer flank | `position_spread(side = "negative")` + `instance_id = "left:..."` |
| Quantitative track (`GC%`, coverage) | Outer flank clear of ticks | `layout_track(side = "negative")` + `layout_sequences(gap = 18)` |

## Preserving stable keys (`id` and `feature_id`) before adding labels {#keys}

Whenever preparing a figure that will carry `geom_gene_label()` (covered in `3.5.9`) or scoped `scale_for()` palettes, assign both **`id = "genes"`** on `geom_gene()` and **`feature_id`** inside `aes()` right from the start. Those two keys insulate label links and fill scales completely against later filtering, sorting, or layering additional tracks (`id = "trnas"`).

## Transparent filtering for real viral and bacterial GFF3 imports {#filtering}

On real phage or bacterial genomes carrying `50–200` CDS entries, plotting every tiny `120 bp` ORF creates unreadable noise along both columns. Filter purely for visual clarity inside `dplyr`—e.g., `genes |> filter((end - start + 1) >= 1200)` as shown in `sankey-intermediate`—and state that threshold transparently in your caption while preserving the **unfiltered `genes` table** for gene counts and `stat = "coverage"` tracks!

## Troubleshooting gene lanes, island bands, and crowded sites {#features-troubleshoot}

- **Adjacent CDS arrows still graze each other:** Increase `lane_gap` from `1.2` to `2.0` (`mm`) or trim gene `thickness` slightly inside `geom_gene()`.
- **Translucent island band washes out backbone arrows:** Move `geom_seq_region()` *above* `geom_seq_arrow()` in your `+` chain so it renders behind the ruler.
- **SNP diamonds stay piled together despite `position_spread()`:** Confirm `padding` is positive (`0.6–1.0 mm`) and `max_displacement` (`mm`) gives ample room for the full cluster width (`12–22 mm` for tight clusters).
- **Strand colours collide with ribbon identity colours:** Assign explicit `id` names (`"hits"`, `"genes"`) and isolate both fill scales with `scale_for(..., layers = ...)`.

## Distinguishing `geom_gene()` polarity arrows from `geom_seq_region()` spans {#gene-vs-region-sankey}

Both `geom_gene()` and `geom_seq_region()` consume 1-based closed ascending intervals (`seq_id`, `start`, `end`), yet they communicate distinct biological layers. Reserve **`geom_gene()`** for strand-bearing coding sequences, tRNAs, and regulatory cassettes where arrowhead polarity matters; reserve **`geom_seq_region()`** for unstranded composite spans—genomic islands, prophage coordinates, repeat arrays, or GC-skew troughs—where a soft translucent band wraps cleanly behind both backbones and individual gene arrows without competing visually with arrowheads.

## Managing high-density SNP clusters with `position_spread()` {#spread-tuning}

When dozens of point mutations cluster inside a narrow `50 bp` hotspot, tune two physical parameters together on `position_spread()`: **`padding`** (`mm` gap separating neighbouring diamond rims, typically `0.5–1.0 mm`) and **`max_displacement`** (`mm` envelope capping how far crowded markers travel off the spine). Keeping `side = "negative"` on the left query bank directs fanned stems gracefully outward into empty page margin rather than stabbing into the central ribbon corridor. Check visually that every stem still connects squarely back to its exact coordinate tick—remember `ggchord` never silently deletes or averages overlapping SNPs!

## Keeping annotations aligned after `orientation = -1` flips {#flipped-annotations}

Because `geom_gene()`, `geom_seq_region()`, and `geom_site()` all inherit the layout transform applied by `layout_sequences()`, flipping sequence **B** (`orientation = c(B = -1)`) automatically flips its CDS arrows, island intervals, and SNP tick positions in exact lockstep on **both** mirrored columns! You never need to recompute `L - start + 1` or reverse `strand` symbols inside your data frame—source truth stays untouched while the rendered figure reflects biological orientation accurately.

## Visual ink hierarchy for multi-annotation Sankey figures {#annotation-ink}

Apply a calm three-level visual weight whenever stacking islands, CDS arrows, and SNPs together: place translucent `geom_seq_region()` backdrops at `alpha = 0.18–0.22` behind everything; draw dark neutral spines (`linewidth = 1.0–1.2`, `"grey30"`) and refined CDS arrows (`thickness = 2.0–2.4 mm`, hairline border `0.15 mm`) in the middle tier; and reserve bold saturated accent hues solely for the key SNP sites or focal operon you want readers to spot within the first second.

## Matching `thickness` and `clearance` harmoniously on viral genomes {#viral-gene-sizing}

When moving from `100 bp` teaching examples to `30–70 kb` phage genomes, remember that **physical `mm` sizes stay constant**! Default gene arrows (`thickness = 2.0–2.4 mm`) flanked by `clearance = 2.0 mm` and `lane_gap = 1.2 mm` render cleanly beside `linewidth = 1.1` spines across standard `8 × 6 in` to `12 × 16 in` canvases. Avoid shrinking `thickness` below `1.4 mm`—thin slivers lose their pointed arrowhead contour in PDF thumbnails and make `+` vs. `-` strand polarity difficult to read at a glance!

## Keeping `geom_site()` shapes and legends informative {#site-shapes}

When marking two distinct point classes along one genome (such as **SNPs** versus **conserved catalytic motifs**), encode class with **both colour and shape** (`shape = "diamond"` vs. `"circle"` or `"triangle"`) whenever possible so the figure remains legible even in black-and-white printouts. Restrict `size` modestly (`2.4–3.2 mm`) so closely stacked points fan out compactly under `position_spread()` without overshadowing the main homology ribbons.

Always preview any figure mixing `geom_seq_region()`, `geom_gene()`, and `geom_site()` at final export size (`ggsave(..., width = ..., height = ...)`) so fine stems and arrow borders stay cleanly resolved.
