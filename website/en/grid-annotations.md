Because every cell in `coord_grid()` retains both its shared alignment **`column`** and its true gap-free **`pos`**, you can layer quantitative column tracks, source-space motif highlights, staggered restriction cuts, intramolecular pairing arcs, and cross-row comparison ribbons straight onto one nucleotide or protein grid.

## Source-space motif box, staggered cut, and pairing arc together {#overlays}

Start by passing `aln` directly into `ggchord(aln)`. Above the matrix, `alignment_statistics()` feeds per-column non-gap occupancy into a top `geom_track_col()` strip. Inside the matrix, three distinct overlays show both coordinate spaces side by side: **`geom_feature(coord_space = "source")`** frames bases `3..6` of `Mut2` (`AA-TC`) stretching cleanly across column `5`'s gap; **`geom_cuts(coord_space = "column")`** draws a staggered cut on `Ref` between columns `2` and `6`; and **`geom_link_line(route = "arc")`** arches cleanly from column `2` to column `7` on `Ref`:

{{example:grid-cuts-arcs}}

Notice how clean that visual grammar stays when each overlay claims one distinct colour and role: teal open box for the source-space motif, terracotta stepped stroke for the restriction cut, and plum arc for base pairing—while the underlying alignment tiles remain clearly readable.

## Cross-row ribbons (`geom_link_ribbon()`) and point links (`geom_link_line()`) {#cross-row}

In addition to intramolecular arcs (`seq_id == seq_id2`), **`coord_grid()` supports cross-row links connecting two different rows inside the same wrapped block!** Below, a translucent slate-blue **`geom_link_ribbon()`** links `Ref` columns `3..6` cleanly to gapped `Mut2` columns `3..8`, while a crisp terracotta **`geom_link_line()`** pins the exact substitution column `12` between `Ref` and `Mut1`:

{{example:grid-cross-row-links}}

Keep cross-row ribbons highly translucent (`alpha = 0.22–0.32`) whenever spanning across an intermediate row (`Mut1` above) so every letter underneath remains sharp and readable! Also note one explicit guardrail: links spanning *across separate wrapped blocks* fail loudly rather than drawing misleading broken lines across block breaks.

## Understanding `row_id` when overlaying annotations on a grid {#row-id}

On `coord_grid()`, overlay geoms such as `geom_feature()`, `geom_cuts()`, `geom_link_line()`, and `geom_link_ribbon()` pair `seq_id` with **`row_id`** (matching the displayed alignment row, identical to `seq_id` for unique records). Setting `inherit.aes = FALSE` on each overlay data frame keeps column names clean without colliding with the grid's global residue aesthetics.

## Choosing `coord_space = "column"` vs. `"source"` on overlays {#spaces}

Review `3.8.3` for the full coordinate lookup workflow: use **`"column"`** when drawing consensus features, alignment-wide secondary-structure brackets, or inter-column cuts shared across rows; use **`"source"`** when highlighting a specific molecule's UniProt catalytic motif, GFF3 feature, or PCR primer so internal dashes never shift the box off target.

## Troubleshooting grid overlays quickly {#overlays-troubleshoot}

- **Cross-row ribbon hides the letters behind it:** Lower `alpha` to `0.25` and set `fill` to a restrained hue.
- **Overlay fails on a wrapped alignment:** Confirm both ends of every `geom_link_line()` / `geom_link_ribbon()` lie inside the *same* `columns_per_line` block.
- **Cut step appears shifted relative to recognition motif:** Check `boundary` / `boundary2` integers (`0..C` inter-column edges) and verify `coord_space = "column"`.
- **Motif box accidentally clips inside a dark cell:** Use `fill = NA` with a contrasting `linewidth = 0.9–1.2` stroke.

## Reading intramolecular pairing arcs (`route = "arc"`) on RNA and DNA motifs {#arc-reading}

Whenever visualizing a hairpin promoter, CRISPR repeat stem-loop, or tRNA anticodon arm, **`geom_link_line(route = "arc")`** arches cleanly from column `pos` to column `pos2` along the *exact same* sequence row (`seq_id == seq_id2`). Nested concentric arcs immediately reveal canonical Watson–Crick stems, while crossing arcs expose rare pseudoknots without cluttering the base tiles underneath.

## Understanding staggered restriction cuts (`boundary` and `boundary2`) {#grid-cuts-detail}

Unlike base tiles indexed from `1..C`, inter-column cleavage bonds run strictly from **`0..C`**. Passing `boundary = 2` and `boundary2 = 6` to **`geom_cuts(coord_space = "column")`** draws a crisp horizontal overhang connector between the top-strand nick (right after column `2`) and the bottom-strand nick (right after column `6`), making `5'` and `3'` sticky ends unmistakable right inside the alignment matrix!

## Combining `geom_feature()` boxes cleanly without obscuring residue letters {#box-styling}

Never paint an opaque filled `geom_feature()` rectangle directly atop coloured alignment letters! Keep **`fill = NA`**, choose a calm high-contrast stroke (`#187B77` teal or `#B54F39` terracotta), and tune `linewidth = 0.9–1.2`. On dense motifs sitting directly inside a column-track figure (`grid-cuts-arcs`), thin crisp borders guide the eye effortlessly straight to the exact target bases.

## Using `geom_link_ribbon()` to connect shifted homologous blocks across indels {#ribbon-indels}

When one sequence carries a `2`-base insertion pushing a conserved `4`-base motif two columns rightward relative to another row, a vertical box looks slightly misaligned—whereas a softly translucent **`geom_link_ribbon(fill = "#2B5C7A", alpha = 0.28)`** connects the exact homologous intervals diagonally across the gap (`grid-cross-row-links.png`), proving correspondence visually in half a second.

## Checking why links cannot span across wrapped `columns_per_line` blocks {#no-cross-block}

If an intramolecular pairing arc tries connecting column `4` (inside wrap block `1`) to column `35` (inside wrap block `2`), `ggchord` refuses loudly rather than slicing a bogus line through the empty gap between blocks! Whenever long-range pairings span past your wrap width, either widen `columns_per_line` to hold both ends inside one block or switch to a zoomed `coord_collinear()` / `coord_circular()` overview (`3.3` / `3.6`) showing the complete molecule unbroken.

## Layer ordering checklist for clean multi-overlay grid figures {#overlay-order}

Build overlay stacks strictly from background to foreground for predictable visual polish: (1) `geom_grid()` (or `geom_residue_tile()`), (2) translucent `geom_link_ribbon()` connecting rows, (3) `geom_feature(fill = NA)` motif boxes, (4) `geom_cuts()` cleavage steps, (5) `geom_link_line(route = "arc")` arches above the row, and (6) `geom_consensus()`, `layout_track()`, and `geom_logo()`. Keeping that order avoids accidental z-order clashes completely.

## Keeping overlay tables reproducible in named data frames {#overlay-repro}

Rather than pasting magic column integers inside every layer call, define three tiny named data frames (`motif_src`, `cut_ev`, `pairs_arc`) at the top of your script with brief biological meaning comments. Updating a motif coordinate or testing an alternative enzyme cut takes a single one-line edit while keeping the `ggchord(aln) + ...` plotting block wonderfully uncluttered.

## Using `geom_site()` to pin single-base variants or active residues {#grid-site}

Not every biological annotation spans a multi-base box! When spotlighting a single phosphorylation serine (`Ser142`) or SNP hotspot inside a compact alignment, **`geom_site()`** anchors a crisp point symbol right on that exact residue column (under either `coord_space = "column"` or `coord_space = "source"`) without boxing off neighbouring letters or cluttering row labels.

## Distinguishing `geom_feature()` vs. `geom_cuts()` for nucleic-acid editing maps {#crispr-cuts}

Genome-editing figures (CRISPR-Cas9, Cas12a, prime editing) read wonderfully on `coord_grid()`: frame the `20 nt` protospacer and `PAM` box cleanly with open `geom_feature(fill = NA)` rectangles (using two distinct strokes for guide vs. PAM), and mark the exact blunt or staggered cleavage site using **`geom_cuts()`** at inter-base `boundary` integers! Readers grasp guide targeting, overhang polarity, and repair indels simultaneously on a single crisp grid.

## Keeping `geom_link_line(route = "arc")` curves clear of top tracks and logos {#arc-clearance}

Remember that `geom_link_line(route = "arc")` arches upward above the target sequence row in proportion to the column distance separating `pos` and `pos2`. Long-span arches linking columns `2` and `14` rise noticeably taller than short arches linking columns `2` and `5`—so leave comfortable `gap` clearance inside any top `layout_track()` above the alignment, and verify visually that nested arches never graze the conservation bars!

## Combining multiple `geom_feature()` classes via `aes(colour = ...)` {#multi-feature-cls}

When marking two distinct functional classes—say, a binding motif box and an active-site box—inside one alignment grid, put a `type` column inside your annotation table and map `aes(colour = type)` on `geom_feature(fill = NA)` rather than hard-coding separate unnamed layers. Pair with `scale_colour_manual()` to give readers one tidy, self-explanatory legend distinguishing every box stroke on the page.

## Checking cross-row ribbon endpoints across gapped sequences {#ribbon-gap-check}

Look closely at `grid-cross-row-links.png`: under `coord_space = "column"`, `start = 3, end = 6` on `Ref` expands smoothly across `Mut2`'s `start2 = 3, end2 = 8` (covering the `2`-base gap visually). Always double-check both ends of every `geom_link_ribbon()` against the printed letters immediately above and below the band—a single off-by-one integer immediately jumps out at single-character resolution!

## Keeping overlay clutter disciplined on large multi-row MSAs {#overlay-restraint}

A single `grid` plot easily holds `2–3` motif boxes, `1–2` restriction cuts, and `3–5` clean pairing arcs on a compact `15–25`-column alignment. Once you need to compare `20+` overlapping annotations across `15` rows, split overlays into two crisp stacked `ggchord_fusion()` panels (one panel highlighting motifs/cuts, one panel showing pairing arcs) so neither view turns into tangled visual spaghetti.

## Verifying cut overhang polarity on `geom_cuts()` {#verify-cut-polarity}

On a zoomed DNA grid, compare `boundary` and `boundary2` directly against the printed nucleotides immediately left and right of each vertical drop line—catching a reversed `5'` vs. `3'` overhang takes literally two seconds at character scale.

## Documenting intramolecular arc colour meanings {#doc-arc-colours}

When plotting both canonical stem pairings and alternative pseudoknot contacts inside one `geom_link_line(route = "arc")` layer, map `colour` to a clean `pairing_type` column rather than drawing anonymous purple curves that leave readers guessing.

## Keeping overlay legend titles concise {#overlay-legend-short}

Use brief legend titles (such as `Feature` or `Pairing`) so overlay guides never push the alignment columns sideways.
