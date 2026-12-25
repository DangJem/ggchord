Connecting ribbons carry the directional evidence of every Sankey plot. Beyond the default curved band, `ggchord` equips `coord_sankey()` with five high-leverage corridor tools: **hit bundling (`bundle_ggchord_links()`) with horizontal banks**, **`route = "curve"` vs. `"straight"`**, **endpoint gradients and directional tips**, **smooth obstacle avoidance (`avoid = "smooth"`)**, and **single-base point links (`geom_link_line()`)**. Combining them purposefully keeps dense comparisons crisp and unmistakable.

## Horizontal banks, hit bundling, and directional ribbon tips {#horizontal-and-tips}

Setting `coord_sankey(axis = "x")` rotates the query bank along the top and the subject bank along the bottom. On dense BLAST outputs containing dozens of adjacent fragments, calling **`bundle_ggchord_links()`** *before* plotting collapses neighbouring collinear matches into clean summary corridors carrying `n_members`, while `geom_link_ribbon(tip = "to")` stamps crisp directional arrowheads pointing from query down to subject:

{{example:sankey-horizontal-tips}}

Notice three clean facts about bundling before plotting:

- **`bundle_ggchord_links()` preserves source auditability:** It aggregates member rows into explicit summary corridors without modifying `genome_comparison_example$links`, storing exact member count inside `n_members` for transparent `fill` mapping.
- **Set `min_bundle = 2` to suppress isolated noise:** Only regions supported by at least two nearby collinear HSPs merge into bundled corridors; tuning `bins = 12` controls spatial granularity along each genome.
- **Directional tips clarify top-to-bottom flow immediately:** Even on a wide landscape banner with zero legends describing column order, `tip = "to"` tells readers immediately which row acts as query and which acts as subject.

## Compare curved S-ribbons against straight bands {#routes}

Two ribbons crossing inside a narrow corridor (`A 18–40` → `B 48–70` and `A 56–78` → `B 16–38`) behave very differently under **`route = "curve"`** versus **`route = "straight"`**. Compare both routes directly side by side:

{{example:sankey-ribbon-routes}}

Inspect the visual clarity of each route:

- **`route = "curve"` (left):** Horizontal tangent handles keep ribbon exits and landings strictly perpendicular to both rails, producing classic smooth Sankey S-curves whose width stays visually consistent from start to finish.
- **`route = "straight"` (right):** Sharp diagonal polygons link exit and landing corners directly with zero bezier bend—occasionally sharper for tiny sparse tables or minimalist network diagrams, yet visually harsh when thick crossing bands slice steeply across each other at tight angles.

Remember one strict view boundary enforced by `R/coord-sankey.R`: **`coord_sankey()` supports `route = "curve"` and `route = "straight"`—not `route = "shared"`** (calling `route = "shared"` stops explicitly with an error telling you to use `route = "curve"`).

## Encode direction with endpoint gradients and pointed tips {#gradient-tips}

When you want to emphasize directional flow from a query reference (`Source`) to a target genome (`Target`) without mapping a quantitative metric like `identity_pct`, combine **`fill_mode = "endpoint"`** (`fill_from` → `fill_to`) with **`tip = "to"`** and **`tip_length = 3.2`**:

{{example:sankey-gradient-tips}}

Follow two restrained styling guidelines so endpoint gradients read effortlessly: stick to a calm two-hue transition (such as slate blue `#2A6B8F` → muted terracotta `#C97C4B`), and keep `tip_length` modest (`2.5–4.0 mm`) so pointed tips sharpen the landing edge without distorting perceived interval width. Because `fill_mode = "endpoint"` interpolates directly between `fill_from` and `fill_to`, avoid simultaneously mapping `aes(fill = identity_pct)` on the same ribbon layer.

## Carve clean pockets around CDS arrows with `avoid = "smooth"` {#avoid}

When a broad homology band leaves a spoke or rail carrying coding arrows on the exact same flank, default rendering (`avoid = "none"`) paints directly across the red CDS arrow, dulling its colour and hiding its head. Turning on **`avoid = "smooth"`** carves a smooth white pocket cleanly around the gene polygon:

{{example:sankey-ribbon-avoid}}

Check both panels at sequence **A**: on the left (`avoid = "none"`), the teal band washes over the red plus-strand arrow and turns it muddy brown; on the right (`avoid = "smooth"`), the ribbon pulls neatly back around the arrow collar while keeping full `15..70` contact ticks visible along the spine! Place `geom_link_ribbon()` *before* `geom_seq_arrow()` and `geom_gene()` so sharp dark spine strokes and gene outlines always sit on top.

## Connect exact single-base anchors with `geom_link_line()` {#point-links}

Ribbons represent homologous intervals (`start..end`), whereas **catalytic residues, SNP pairs, motif anchors, and breakpoints** live at single coordinates (`pos`, `pos2`). Switch to **`geom_link_line()`** with `route = "curve"` and a closed `grid::arrow()` head:

{{example:sankey-point-links}}

Verify the canonical column contract: **map `seq_id` + `pos` and `seq_id2` + `pos2`** (never interval columns `start`/`end`) when drawing point links. Notice how the `A → B` links flow left-to-right while the `B → A` motif arrow (`seq_id = "B", seq_id2 = "A"`) cleanly respects explicit query/subject column order regardless of sequence name!

## Quick reference table for Sankey link controls {#ribbon-table}

| Parameter | Function | Options / default | Purpose |
| --- | --- | --- | --- |
| `route` | `geom_link_ribbon()`, `geom_link_line()` | `"curve"` (default), `"straight"` | Smooth S-curves vs. straight polygons (`"shared"` unsupported) |
| `avoid` | `geom_link_ribbon()` | `"none"` (default), `"smooth"` | Carves smooth white collar around rail CDS arrows |
| `fill_mode`, `fill_from`, `fill_to` | `geom_link_ribbon()` | `"solid"` (default), `"endpoint"` | Query-to-subject colour gradient |
| `tip`, `tip_length` | `geom_link_ribbon()` | `"none"`, `"to"`, `"from"`, `"both"` / `mm` | Adds directional arrowhead tip to ribbons |
| `arrow` | `geom_link_line()` | `grid::arrow(...)` | Pointed head for directed single-base links |
| `bins`, `min_bundle` | `bundle_ggchord_links()` | Positive integers | Spatial resolution and minimum hits per summary bundle |

## Troubleshooting Sankey ribbons and point links {#ribbon-troubleshoot}

- **Error `coord_sankey(): route = 'shared' is unsupported`:** Switch back to `route = "curve"` (optionally paired with `avoid = "smooth"`).
- **Semi-transparent ribbons obscure red/blue CDS arrows:** Enable `avoid = "smooth"` and move `geom_gene()` *after* `geom_link_ribbon()` in the `+` chain.
- **No lines appear with `geom_link_line()`:** Check that `aes()` maps `pos` and `pos2` rather than `start`/`end`/`start2`/`end2`.
- **Two thick `route = "straight"` ribbons look pinched at crossings:** Switch to `route = "curve"` and lower `alpha` to `0.42–0.52` with a crisp `0.25–0.30 mm` border stroke (as in `case-sankey.R`).

## Layering adjacent versus cross-row links cleanly (the flagship pattern) {#layering-links}

One of the cleanest tricks from the four-genome flagship script (`case-sankey.R`) is **splitting a single link table into two independent `geom_link_ribbon()` layers**: one layer for strong **local / adjacent** flows (`alpha = 0.50`, clean borderless interior) and a second layer for distant **cross-row** flows (`alpha = 0.33`, subtle thin border `#547568`, `linewidth = 0.28`). Because both layers share the identical `scale_fill_identity_pct()` colour ramp, **every ribbon still reports exact quantitative identity honestly**, while readers visually separate local collinear blocks from long-range jumps effortlessly!

## Deciding between `bundle_ggchord_links()` and raw unbundled HSPs {#bundle-decision}

Use **`bundle_ggchord_links()`** strictly for **high-density overview figures** where dozens or hundreds of tiny fragmented BLAST hits merge into clean macro-scale corridors (`n_members` shaded clearly). When a comparison holds fewer than `15–20` core HSPs—or when your manuscript discusses one specific breakpoint, deletion gap, or micro-inversion—plot the **unbundled raw hits** directly so no tiny gap or flipped segment gets smoothed away visually. Always record `bins` and `min_bundle` right beside your figure caption whenever bundling is enabled!

## Checking `geom_link_line()` arrow direction and aesthetics {#line-arrow-tips}

Because `geom_link_line()` draws thin one-dimensional curves rather than wide filled polygons, it consumes **`colour` and `linewidth`** (never `fill`). When adding a closed arrowhead (`grid::arrow(length = grid::unit(2.4, "mm"), type = "closed")`), keep `linewidth` balanced (`0.7–1.1`) so stems read cleanly against `linewidth = 1.1` sequence spines without overpowering delicate CDS arrows sitting along either column.

## Combining `fill_mode = "endpoint"` with `alpha` and subtle outlines {#endpoint-polish}

Endpoint colour gradients (`fill_mode = "endpoint"`) look sharpest when paired with **slightly higher opacity (`alpha = 0.68–0.78`)** and **no heavy dark border** (or a hairline `linewidth = 0.18` outline), allowing the continuous colour sweep from query blue to subject terracotta to carry directional flow naturally across the corridor. When more than `6–8` gradient ribbons cross heavily over one another, dial `alpha` back down to `0.45–0.55` so crossing intersections stay transparent and easy to trace without turning muddy.

## Interpreting `n_members` faithfully on bundled Sankey banners {#bundle-interpretation}

Whenever shading bundled ribbons by `fill = n_members`, remember that **`n_members` measures alignment fragment count, *not* percent nucleotide identity or evolutionary age**. A corridor merging `12` tiny `200 bp` repeats displays a higher `n_members` than a single continuous `15 kb` `99%` identical collinear block! Always label the legend clearly as `"Merged hits (n)"` (or `"Bundle size"`) and report `bins` and `min_bundle` alongside the caption so readers interpret visual intensity with scientific precision.

## Checking self-link intersections alongside cross-genome ribbons {#self-plus-cross}

When combining horizontal self-links (`A → A`) with diagonal cross-genome ribbons (`A → B`) inside one corridor, draw the **diagonal cross-links first** and the **shorter horizontal self-links second** (or adjust `alpha` gently). That ordering lets crisp teal/purple self-repeat bands stay cleanly visible on top of wide sweeping inter-genome bridges without losing either layer's contact ticks along either column.

Note that on `coord_sankey(axis = "x")`, `tip = "to"` automatically points straight downward toward the subject bank—making flow direction unmistakable even without an extra axis label or legend entry.
