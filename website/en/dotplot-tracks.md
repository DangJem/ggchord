Dot plots answer *where* two sequences agree; marginal sequence tracks explain *why*—marking high-GC islands, replication origins, repeat clusters, or sequencing coverage right beside the matching matrix coordinates. Because **`coord_dotplot()`** is intentionally a clean two-axis plane, you layer k-mers + HSPs directly inside `coord_dotplot()` and mount marginal tracks cleanly beside it using **`ggchord_fusion()`**.

## Combine grouped axes, 17-mer dots, and BLASTN HSPs {#grouped-matrix}

Before adding external marginal strips, see how rich a single `coord_dotplot()` panel already becomes when combining three layers: clade-grouped `layout_dotplot()` gutters (`x_group_gap = 18000, y_group_gap = 18000`), faint exact `17`-mer word hits (`geom_dotplot_point(alpha = 0.3, size = 0.35)`), and bold coloured BLASTN HSP segments (`geom_dotplot_segment(linewidth = 0.9)`) topped with `geom_seq_group_label(bracket = TRUE)`:

{{example:dotplot-marginal-tracks}}

Notice the architectural clarity verified directly against `R/geom-link-line.R` and `R/geom-ribbon.R`: **`coord_dotplot()` accepts `geom_dotplot_point()` and `geom_dotplot_segment()` (plus standard overlays like `geom_point()` and `geom_tile()`), not `geom_link_line()` or `geom_link_ribbon()`.** Keeping link-band geoms separate from dot-plot coordinates prevents confusing mixed geometry errors.

## Attach a top GC% marginal track with `ggchord_fusion()` {#marginal-tracks}

To stack a crisp `GC%` profile right above a `pUC19` self-dotplot, build the top strip as a slim `coord_collinear()` plot (`layout_track("gc", side = "positive", thickness = 16, gap = 2.5)` + `geom_track_area()`), build the lower panel as a square `coord_dotplot(ratio = 1)` self-dotplot, and join them vertically via **`ggchord_fusion()`** + **`layout_fusion_grid(ncol = 1, heights = c(1, 3.2))`**:

{{example:dotplot-fusion-marginal}}

Because both panels ingest the exact same `pUC19.fna` sequence table, every GC peak or AT-rich trough above lines up cleanly over its corresponding coordinate inside the `11`-mer self-dotplot below—instantly highlighting whether repeat hotspots sit inside GC-rich cloning segments or AT-rich origins.

## Dual marginal tracks (top + right) using a `layout_fusion_grid()` matrix {#dual-margin}

For full publication polish on a self-dotplot or two-genome matrix, supply a **2×2 character `design` matrix** inside `layout_fusion_grid()` (verified against `R/fusion.R`: `design` must be a character matrix, using `NA_character_` for the empty top-right corner!). Combine a horizontal `coord_collinear()` GC% track on top (`"top"`), a vertical **`coord_collinear(axis = "y")`** GC% track on the right (`"right"`), and the `coord_dotplot()` square in the bottom-left (`"dot"`):

{{example:dotplot-fusion-dual-margin}}

Remember that exact argument name discovered from `coord_collinear()`: vertical collinear tracks use **`axis = "y"`** (not `orientation = "vertical"`). Setting matching `scale_seq_continuous()` breaks (`1, 1000, 2000, 2686`) on both marginal strips locks visual harmony across all three panels cleanly.

## Choosing heights, widths, and `gap` inside `layout_fusion_grid()` {#fusion-tuning}

Give the dot-plot panel roughly **`3×` to `4×` the space** allocated to each marginal quantitative track (`heights = c(1, 3.2)` or `widths = c(3.2, 1.1)`). Keep `gap` compact (`2–4 mm`) so marginal curves stay visually anchored to the dot-plot axes rather than floating adrift in white space. Whenever placing a horizontal legend below the combined figure, increase overall `ggsave()` height slightly so neither strip feels compressed.

## Troubleshooting Fusion marginal layouts {#tracks-troubleshoot}

- **Error `layout_fusion_grid(): design must be a nonempty character matrix`:** Pass `matrix(c("top", NA_character_, "dot", "right"), nrow = 2, byrow = TRUE)` instead of a patchwork-style string like `"A#\nBC"`.
- **Error `Unexpected coordinate argument` on the right strip:** Use `coord_collinear(axis = "y")` instead of `orientation = "vertical"`.
- **Marginal strip labels collide with the dot plot:** Flip `guide_seq_axis(side = "negative")` on the top strip and `side = "positive"` on the right strip so ticks point away from the inner track.
- **Two tracks drift out of horizontal alignment:** Confirm both `p_top` and `p_dot` share the exact same `seq_id` order and total length.

## Why marginal tracks explain rearrangements seen inside the matrix {#why-marginal}

A dot plot alone shows a crisp rectangular break or repeat cluster at `1,400–1,600 bp`, yet leaves you guessing *what biochemical property* distinguishes that locus. Adding a matched `GC%` area strip right above (and optionally right beside) the matrix frequently reveals an abrupt GC jump—pointing straight to a horizontally transferred pathogenicity island, a synthetic cloning cassette, or an AT-rich replication origin! Putting sequence structure and sequence composition on the same aligned coordinate frame turns raw observation into biological insight.

## Choosing the right `coord_collinear()` track geom for marginal strips {#marginal-geoms}

Because each marginal strip inside `ggchord_fusion()` is a full-featured `coord_collinear()` plot, you have the entire `ggchord` track grammar at your disposal: use **`geom_track_area()`** for smooth continuous profiles like sliding-window `GC%` or RNA-seq depth; use **`geom_track_bar(stat = "identity")`** for binned repeat counts or variant density; use **`geom_track_tile()`** for discrete chromatin states or island calls; or stack compact **`geom_feature()`** gene arrows right along the rail to label exactly which operon flanks a dot-plot breakpoint.

## Exact `layout_fusion_grid()` `design` matrix rules {#design-matrix-rules}

Verified directly against `R/fusion.R`, `layout_fusion_grid()` expects `design` to be a **nonempty character matrix** whose entries match the exact list names supplied to `ggchord_fusion(list(top = p_top, dot = p_dot, right = p_right))`. Empty grid slots use `NA_character_`. For example, placing a top GC strip above a square dot plot plus a right GC strip uses `matrix(c("top", NA_character_, "dot", "right"), nrow = 2, byrow = TRUE)` paired with `widths = c(3.2, 1.1)` and `heights = c(1.0, 3.2)` so the empty top-right corner stays crisp and clean.

## Keeping marginal axes uncluttered with matched `scale_seq_continuous()` breaks {#marginal-axis-sync}

Nothing ruins a marginal-track layout faster than mismatching tick marks—say, `0, 500, 1000, 1500, 2000, 2500` on the top GC strip while the dot plot below labels `1, 1000, 2000, 2686`. Pass the exact same `breaks = c(1, 1000, 2000, seq_df$length[1])` to both marginal strips (with `name = NULL` so redundant axis titles never crowd the seam), letting readers verify vertical and horizontal alignment instantly without reading extra labels.

## Pairing multi-sequence dot plots with `read_bedgraph()` signals {#bedgraph-marginal}

In `dotplot-fusion-marginal.R` and `dotplot-fusion-dual-margin.R`, the `GC%` track loads real sliding-window output straight from `extdata/pUC19-gc-100.bedGraph` using **`read_bedgraph()`**. Computing the bin midpoint (`pos = (start + end) / 2`) maps every BED interval cleanly onto `geom_track_area()`—the exact same workflow applies directly to ChIP-seq peaks, ATAC-seq accessibility, methylation profiles, or RNA-seq coverage exported from standard bioinformatics pipelines.

## When to keep one pure `coord_dotplot()` panel vs. adding margins {#keep-simple-vs-margin}

Skip marginal strips when your dot plot already compares `4 × 4` or `6 × 6` sequences—squeezing four separate GC tracks above four columns crams tiny curves into unreadable slivers. Reserve **`ggchord_fusion()`** marginal tracks specifically for **single-sequence self-dotplots** and **focused pairwise comparisons** (`1 × 1` or `1 × 2`), where every GC peak or annotated CDS aligns cleanly at generous width.

## Separating continuous Y axes across top and right marginal strips {#dual-margin-y}

In a *pairwise* `Query vs. Subject` dual-margin plot, the top strip describes **Query** properties (say, `GC%`) while the right strip can describe a completely *different* **Subject** signal (say, `Read depth`). Because `p_top` and `p_right` are independent ggplot objects inside `ggchord_fusion()`, each one owns its own `scale_for(scale_y_continuous(...))` with zero accidental scale collisions—and readers see both exact physical units cleanly beside their matching axes.

## Avoiding common `coord_dotplot()` vs. `coord_collinear()` layer mix-ups {#mixup-guard}

When assembling a `ggchord_fusion()` figure from multiple panels in the same R script, it is easy to accidentally drop `geom_track_area()` onto `p_dot` or `geom_dotplot_point()` onto `p_gc`. Keep a clear mental boundary: **`p_dot`** (`coord_dotplot()`) holds *two-axis* alignment layers (`geom_dotplot_point()`, `geom_dotplot_segment()`, plus `geom_point()`/`geom_tile()`), whereas **`p_top` and `p_right`** (`coord_collinear()`) hold *one-axis* rail layers (`geom_seq()`, `geom_feature()`, `geom_track_area()`, `geom_track_bar()`, `geom_track_tile()`).

## Tuning `thickness` and `gap` on marginal collinear strips {#marginal-mm}

On a `7.6 × 7.4 in` dual-margin figure like `dotplot-fusion-dual-margin`, setting `thickness = 12` and `gap = 2` (in physical millimetres) produces slim, crisp GC% strips that echo the main matrix without overpowering it. Pushing `thickness` past `25 mm` turns marginal strips into dominant charts that visually hijack the square dot plot underneath; keeping them lean ensures readers read the dot-plot diagonal first and consult marginal composition curves second.

## Handling `coord_collinear(axis = "y")` tick placement on right-hand tracks {#right-axis-ticks}

Notice how clean the right-hand terracotta strip looks in `dotplot-fusion-dual-margin.png`: setting `layout_track("gc_y", side = "negative", ...)` places the shaded area curve facing inward toward the dot plot, while `guide_seq_axis(side = "positive")` keeps numeric sequence ticks (`1`, `2000`, `2686`) facing cleanly outward along the far right spine! Reversing those two signs puts tick numbers straight on top of the curve—always orient ticks *outward* away from filled tracks.

## Adding a gene annotation strip directly above a pairwise dot plot {#gene-marginal}

GC% is far from the only signal worth aligning beside a dot plot! Swap `geom_track_area()` for a clean `geom_feature()` CDS arrow strip (using `position_lanes()`) right inside `p_top` to label key operons, antibiotic-resistance genes, or mobile elements directly above a rearrangement breakpoint. Readers immediately connect an inversion or duplication inside the dot plot to the exact named genes flanking both ends.

## Synchronizing colour palettes between the dot plot and marginal tracks {#margin-palette-sync}

Use a restrained two-tone palette tying the main panel and margins together cleanly: slate blue (`#2B5C7A`) connects the query dots and top GC strip, while muted terracotta (`#B54F39`) highlights the subject/right GC strip (or reverse-strand matches). Keeping background paper uniform (`#FFFFFF` or `#FFFCF5`) across all panels ensures `ggchord_fusion()` feels like one cohesive graphic rather than three screenshots pasted together.

## Exporting Fusion dot-plot figures at crisp square-ish proportions {#fusion-export-size}

With `widths = c(3.2, 1.1)` and `heights = c(1.0, 3.2)`, the combined `2 × 2` grid stays nearly square (`4.3 : 4.2`). Exporting on a matching near-square canvas (`width = 7.6, height = 7.4 in`) keeps the `coord_dotplot(ratio = 1)` square generous while giving both marginal GC curves clean vertical relief. Check `device = "pdf"` before submission so vector lines and tiny `GC%` tick numbers remain razor sharp at any print magnification.
