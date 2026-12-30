{{figure:case-fusion-tracks}}

This two-panel Fusion composition pairs a **five-track chord overview** (**A**) with a **borderless multi-track codon alignment** (**B**) across the four complete bacteriophage genomes (`MT108731.1`, `MT118296.1`, `OQ646790.1`, and `OR222515.1`). Instead of zooming into a single sequence, four dashed trajectories pull out the orthologous **ribonucleotide reductase large subunit (`RNR-L`)** locus from every genome simultaneously and converge—with zero crossings—into one 54 bp (18 frame `+0` codon) alignment.

## Build orthogonal genome-wide tracks and the four-way RNR-L locus {#inputs}

All inputs come directly from `genome_comparison_example` and `flagship_fusion_example`. On Panel **A**, the chord backbone shows major CDS (`>= 850 bp` or named products), highlights the four orthologous `RNR-L` coding blocks with `geom_feature()`, marks the exact 54 bp convergence midpoint with `geom_site()`, and links those four anchors with subtle `geom_link_line()` chords.

{{snippet:case-fusion-tracks:inputs}}

Each of the five outer rings on Panel **A** encodes a distinct biological metric computed directly from the bundled FASTA sequences and BLASTn alignments—no signal is repeated across rings:

1. **Ring 1 (`geom_track_tile()`)** — sliding-window GC content (`54–68%`, warm sand to clay).
2. **Ring 2 (`stat_coverage()`)** — multi-genome BLASTn HSP depth (`0–3.2×`, muted plum).
3. **Ring 3 (`geom_track_area()` + `geom_track_line()`)** — GC skew `(G-C)/(G+C)` (`-0.11` to `+0.11`, steel blue).
4. **Ring 4 (`geom_track_step()` + `geom_track_point()`)** — cross-genome shared 11-mer rate (`0–100%`, sage green with top-decile peak markers).
5. **Ring 5 (`geom_track_bar(baseline = 0)`)** — purine skew `(R-Y)/(R+Y)` (`-0.09` to `+0.09`, warm ochre vs slate grey).

{{step:case-fusion-tracks:signals}}

## Layer five non-redundant outer tracks around the chord {#chord}

Three layout details keep the five-ring chord calm and legible. First, `position_offset_ends(offset = -4.5, offset2 = -4.5)` retracts interior ribbons and point links away from the backbone so they never collide with arrowheads or features. Second, curated major CDS sit outside the backbone (`position_offset(1.9)`) with a `4.6 mm` gap before Ring 1. Third, `layout_sequences(gap = c(8, 8, 8, 38))` paired with `coord_chord(start_angle = 19)` opens a clean 12 o'clock corridor where the five colour-coded ring titles stack horizontally between the arc tips.

Because the backbone, CDS arrows, `RNR-L` blocks, anchor diamonds, and anchor links all share one discrete `scale_colour_manual(aesthetics = c("colour", "fill"))`, `ggchord` automatically synthesizes a compact **five-role composite legend** for the four genomes.

{{snippet:case-fusion-tracks:chord}}

## Converge four loci into a borderless 18 × 3 codon alignment {#grid}

Panel **B** arranges the 54 bp alignment into three six-codon blocks (`columns_per_line = 18L`) so the aspect ratio naturally balances the chord on the left. Setting `panel.border = element_blank()` and `axis.line = element_blank()` removes the L-shaped frame inherited from the publication theme, while ordering rows top-to-bottom as `MT108731.1`, `OR222515.1`, `MT118296.1`, and `OQ646790.1` matches the vertical heights of their anchors on Panel **A**.

Above each block, `geom_logo()` combines with a shared Shannon conservation track (`geom_track_col()` + `geom_track_step()`). Below each block, `geom_track_tile()` classifies every column as **Invariant**, **Synonymous SNP**, or **Nonsynonymous SNP** in frame `+0`.

{{snippet:case-fusion-tracks:grid}}

## Link chord anchors to alignment rows without crossings {#assembly}

`ggchord_fusion(..., guides = "collect")` gathers the legends into a balanced two-row bar spanning the full figure width, keeping the proportional five-step `Identity (%)` bar (`96 mm`) and the `Ring 1: GC (%)` gradient (`58 mm`) easy to read. Four dashed `geom_link_line()` trajectories connect each genome's `RNR-L` midpoint on Panel **A** straight to column 1 of its matching row in Panel **B**.

{{snippet:case-fusion-tracks:assembly}}

## Design choices worth adapting {#design-notes}

| Design element | Implementation in `case-fusion-tracks.R` | Why it works & how to adapt |
| --- | --- | --- |
| Five orthogonal rings | GC%, BLASTn depth, GC skew, 11-mer sharing, purine skew | Demonstrates `tile`, `stat_coverage`, `area + line`, `step + point`, and baseline `bar` without duplicating signals |
| 12 o'clock title corridor | `gap = c(8, 8, 8, 38)` with `start_angle = 19` | Creates an unobstructed horizontal header slot aligned to the five outer arc tips |
| Non-colliding palette | Distinct hues per ring; muted clay/plum/blue/sage/ochre | Prevents track hues from competing with the four genome backbone colours or codon SNP tiles |
| Zero-crossing convergence | Match `layout_grid(order = ...)` to anchor heights on A | Turns four cross-panel dashed rays into a crisp, parallel visual bridge |
| Five-role composite key | Shared `aesthetics = c("colour", "fill")` discrete scale | One legend entry summarizes backbone, CDS, feature block, site diamond, and anchor link simultaneously |

## Complete reproducible script {#map}

Run the complete script below in a fresh R session to reproduce the full figure on a `14.4 × 9.2 in` canvas at `120 dpi`.

{{example:case-fusion-tracks}}
