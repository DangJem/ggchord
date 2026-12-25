Horizontal rows are ideal for wide double-column layouts, yet tall single-column journal panels, multi-operon landmark alignments, and publication-grade ruler styling call for three more specialized tools in `coord_collinear()`: **vertical column orientation (`axis = "y"`)**, **homologous gene `anchor` alignment**, and **shared rulers with physical scalebars and terminal `5'`/`3'` end annotations**.

## Switch to vertical columns with `axis = "y"` {#vertical}

Passing **`coord_collinear(axis = "y", align = "center")`** rotates the entire plot 90° so sequences stand side by side as vertical columns. Every layer rule—ribbons, strand lanes, ticks, labels, and tracks—stays completely unchanged. Adding **`curvature = 0.25`** on `geom_link_ribbon()` arcs connections gently across intermediate columns, while `annotation_seq_end_line()` and `annotation_seq_end_label()` mark terminal `5'` and `3'` polarity directly at `start` and `end`:

{{example:collinear-vertical-anchor}}

Vertical columns shine when you have `2–4` tall, densely annotated sequences and want horizontal room left and right for protein names, GC tracks, or flanking statistics inside a narrow portrait panel.

## Align uneven loci on a homologous `anchor` gene {#anchor-alignment}

Standard `align = "start"`, `"center"`, and `"end"` line up outer edges or midpoints. When comparing operons or gene clusters where flanking lengths differ across strains, however, you almost always want a conserved landmark gene (such as `recA`) to form **one crisp vertical column across every row**.

Pass a two-column data frame (`seq_id` and `pos`) into **`coord_collinear(anchor = ...)`**. Every row slides horizontally so its declared anchor base lands on the exact same vertical line, while each row retains its own authentic `1..L` tick ruler:

{{example:collinear-anchor-demo}}

Trace the terracotta `Anchor (recA)` arrows down the center of the figure: `Locus_A` (`pos = 280`), `Locus_B` (`pos = 520`), and `Locus_C` (`pos = 780`) lock cleanly onto one vertical axis even though their total lengths (`1000`, `850`, `1200 bp`) and upstream flanks differ markedly. You can also supply a named numeric vector instead of a data frame (`anchor = c(Locus_A = 280, Locus_B = 520, Locus_C = 780)`).

## Replace repeated ticks with one shared ruler and scalebar {#shared-ruler}

When every row shares the exact same origin (`align = "start"`), forward orientation, and proportional scale—with **no** per-row `anchor` shift—repeating identical `1..1000` tick rulers above every row adds visual noise. Switch to **`guide_seq_axis(placement = "shared")`** to draw one clean global ruler, and pair it with **`annotation_seq_scalebar()`** so readers can gauge physical span anywhere on the figure:

{{example:collinear-shared-ruler}}

Notice how cleanly `ggchord` protects scientific honesty: if you try to combine `placement = "shared"` with per-row `anchor` shifts, flipped `orientation = -1`, or `length_mode = "equal"`, `ggchord` refuses a misleading single shared ruler and instructs you to use per-row local rulers instead.

And notice one more critical rule: **never place a fake `geom_seq_break()` on an uncropped `1..1000` sequence** simply for decoration. Genuine break marks belong exclusively to cropped display windows introduced via `layout_sequences(windows = ...)` (covered in the next lesson).

## Mark `5'`/`3'` polarity and end-caps cleanly {#end-annotations}

When linear sequences represent fragments, oligos, PCR amplicons, or oriented genomic contigs, explicit terminal end-caps and polarity tags clarify direction immediately—especially when one row is flipped to `orientation = -1`:

{{example:collinear-end-annotations}}

- **`annotation_seq_end_line(ends = "both", length = 4.5)`** draws crisp perpendicular tick caps at the `start` and `end` of each displayed molecule (use `ends = "start"` or `"end"` to mark only one side).
- **`annotation_seq_end_label(ends = "both", labels = c(start = "5'", end = "3'"))`** follows each row's displayed orientation automatically—look at `Fragment_B` (`orientation = -1`): its `5'` label moves neatly to the **right** end and its `3'` label moves to the **left** end!
- **`annotation_seq_ends()`** combines both the perpendicular cap line and the end label in one convenient call (we will use it extensively for double-stranded DNA duplexes in lesson `3.3.5`).

## Decision table: `align`, `anchor`, shared axis, and scalebars {#alignment-table}

| Goal | Recommended setup | Shared axis allowed? |
| --- | --- | :---: |
| Compare full genomes starting at `1 bp`, same direction | `align = "start"`, `length_mode = "proportional"` | Yes (`placement = "shared"`) |
| Center symmetric cassettes of different lengths | `align = "center"` | No (use local per-row ticks) |
| Line up conserved 3′ termini | `align = "end"` | No (use local per-row ticks) |
| Line up an internal marker gene (`recA`, `oriC`) | `anchor = data.frame(seq_id = ..., pos = ...)` | No (`ggchord` blocks misleading shared axis) |
| Include any flipped row (`orientation = -1`) | Keep per-row local ticks + `annotation_seq_end_label()` | No (direction differs across rows) |
| Show quick physical distance reference (`200 bp`, `10 kb`) | `annotation_seq_scalebar(length = ..., location = ...)` | Allowed whenever scale is proportional |

## Combining `anchor`, flipped rows, and ribbons cleanly {#anchor-with-flip}

In real gene-cluster studies, your conserved marker gene (for example `recA` or an integrase) often sits on the **forward strand** in two genomes and on the **reverse strand** in a third. When you combine **`layout_sequences(orientation = c(Locus_C = -1))`** with **`coord_collinear(anchor = ...)`**, `ggchord` evaluates the anchor position directly in **source coordinates** (`1..L`): flipping `Locus_C` reverses all flanking genes onto the same transcriptional direction as `Locus_A` and `Locus_B` while keeping the exact `recA` center base locked on the vertical guideline!

That workflow eliminates guesswork when checking operon synteny around a conserved anchor:

1. **Record the anchor coordinate in true unflipped source coordinates** (such as the gene midpoint `(start + end) / 2` from `read_gff3()`).
2. **Flip any opposite-strand cluster via named `orientation = -1`.**
3. **Keep per-row local axes visible** (`placement = "local"`, the default) so readers can confirm exact `1..L` numbering on each strain without a misleading shared ruler.
4. **Add `annotation_seq_scalebar()`** in a quiet corner (such as `"bottomright"`) so readers can estimate flanking kilobase distances instantaneously across every aligned cluster.

## Checking `axis = "y"` labels, ticks, and legends {#vertical-polish}

When rotating a synteny plot vertically with `coord_collinear(axis = "y")`, remember that horizontal space becomes your tightest budget for side-by-side labels and `geom_seq_label()`. Three adjustments keep portrait figures effortless to read:

- **Use `legend.position = "bottom"`** so wide **Identity (%)** bars and **Strand** legends sit cleanly underneath the vertical columns instead of squeezing columns narrower.
- **Pair `curvature = 0.25`–`0.35` with dashed borders for cross-column ribbons** so matches jumping across a middle column bow gracefully without hiding genes on the column underneath.
- **Keep `anchor = "start"` labels centered above each column:** In vertical mode, sequence names sit cleanly above column starts when `fit = "labels"` is active—giving readers an instant table-like column header for every genome.

## Diagnosing alignment, shared-axis, and scalebar conflicts {#alignment-errors}

Before submitting a manuscript figure built around `anchor`, `axis = "y"`, or `placement = "shared"`, check four quick edge cases that frequently trigger errors or quiet visual confusion:

- **Shared ruler blocked unexpectedly:** `guide_seq_axis(placement = "shared")` refuses to draw whenever rows differ in starting origin (`anchor`), display orientation (`orientation = -1`), alignment mode (`"center"` / `"end"`), or scaling (`length_mode = "equal"`). Keep per-row local ticks (`placement = "local"`) whenever any of those features is active—that strict refusal prevents readers from misreading shifted coordinates.
- **Anchor coordinate outside `1..L`:** Verify every `pos` in your `anchor` table lies strictly inside that genome's registered full length. Out-of-bounds anchors fail immediately so you catch stale coordinates after updating an assembly.
- **Scalebar larger than the shortest row or hidden by ticks:** On a `1,000 bp` window, choose a crisp round `annotation_seq_scalebar(length = 200)` rather than `length = 800`, and shift `location` to whichever corner holds the widest open whitespace (`"bottomright"` or `"bottomleft"`).
- **End-cap `5'`/`3'` tags colliding with `geom_seq_label()`:** When both `annotation_seq_ends()` and left-edge accession names appear on the same row, push `geom_seq_label(anchor = "start")` slightly farther left (`offset_along = -7`) or place accession names centered above each backbone (`anchor = "center", side = "positive"`).

## Placement tips for `annotation_seq_scalebar()` {#scalebar-tips}

`annotation_seq_scalebar()` supports standard corner placements (`"bottomleft"`, `"bottomright"`, `"topleft"`, `"topright"`), accepts exact sequence units (`length = 200` for `200 bp`, `length = 10000` for `10,000 bp`), and formats its text via `label = "200 bp"` or `label = "10 kb"`. Always pick a clean round bar occupying roughly **15%–25%** of the longest row's width, and double-check that it never hides beneath a legend box when exporting at final column dimensions. On figures comparing kilobase or megabase genomes, always include the unit explicitly inside `label` (`"10 kb"`, `"1 Mb"`) so readers never confuse nucleotide scales across supplementary panels.

## Comparing `anchor` alignments against cropped windows {#anchor-vs-windows}

Both `anchor` alignment and display windows help readers compare conserved operons, yet they answer slightly different questions:

- **Use `coord_collinear(anchor = ...)`** when you want to preserve *every flanking base* of unequal loci—for instance showing how a mobile island grew upstream of `recA` in one strain while remaining compact in another—with one homologous gene locked down a vertical reference column.
- **Use `layout_sequences(windows = ...)`** when flanking regions extend tens of kilobases beyond your region of interest and would shrink the conserved cassette to a few millimetres if shown in full.

Even better, you can combine both seamlessly: crop each genome to a generous `±15 kb` locus window via `windows`, then lock the central marker gene onto one crisp vertical guideline via `anchor`—keeping every tick mark honest in original `1..L` coordinates while maximizing annotation legibility across all rows.
