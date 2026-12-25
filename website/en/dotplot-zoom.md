Whole-genome dot plots excel at exposing global synteny, yet subtle breakpoints, short inversions, and tandem repeat units often hide inside a few hundred base pairs. `coord_dotplot()` gives you six crisp controls—`ratio`, `xlim`, `ylim`, `expand`, `clip`, and `fit`—to inspect both broad matrices and razor-sharp local windows without ever subsetting your alignment table destructively.

## Full `coord_dotplot()` signature and parameter roles {#signature}

| Parameter | Default | Role in dot-plot rendering |
| --- | --- | --- |
| `ratio` | `1` | Physical ratio of Y units to X units on the device; `NULL` fills the panel freely |
| `xlim`, `ylim` | `NULL` | Optional increasing numeric pairs `(min, max)` defining a zoomed display window |
| `expand` | `FALSE` | Adds small padding around automatic limits so endpoint markers clear axis lines |
| `clip` | `"on"` | Clips geometry strictly inside the panel (`"on"`) or allows outer group brackets (`"off"`) |
| `fit` | `"geometry"` | Controls whether auto-fitting accounts for core geometry, labels, or manual limits |

## Zoom into a breakpoint window with `xlim` and `ylim` {#zoom-limits}

Because `xlim` and `ylim` zoom the **coordinate viewport** rather than filtering rows out of your data frame, long diagonal segments crossing the window edge remain perfectly intact with accurate slopes! Compare the full `64,323 bp` self-dotplot of `MT108731.1` on the left against the exact `0..25,000 bp` window on the right:

{{example:dotplot-xlim-ylim}}

Notice a subtle nuance when zooming inside a **multi-sequence matrix**: `xlim` and `ylim` operate in the **continuous concatenated axis coordinates** (including `x_gap` and `y_gap`). For example, if sequence `A` spans `1..64,323` and `x_gap = 4000`, sequence `B` begins at `68,324`. Check `map_ggchord_position()` or compute the cumulative offset cleanly whenever zooming straight onto the third or fourth cell of a large matrix.

## How `ratio` changes perceived alignment slope {#ratio-slope}

Compare two plots of the exact same `1,000 bp` query against a `300 bp` subject (`Query 80–260` vs. `Subject 20–200`, exact `1:1` base length). With **`ratio = 1`** on top, every homologous block draws at a genuine **`45°` slope** and the wider horizontal shape reflects the true `3.3:1` length difference honestly. Changing to **`ratio = 2.5`** underneath stretches the vertical axis so the exact same segments look far steeper than `45°`—handy only when compacting ultra-tall panels, and always worth calling out in your figure caption.

{{example:dotplot-ratio-compare}}

Remember never to stack ggplot2's `coord_fixed()` on top of `coord_dotplot()`—ggplot2 permits only one coordinate system per plot, so adding `coord_fixed()` replaces `coord_dotplot()` completely and strips away multi-sequence axes, cell rectangles, and gap layouts! Control aspect ratio solely through `coord_dotplot(ratio = ...)`.

## Choosing `clip = "on"` versus `clip = "off"` {#clip-policy}

Keep the default **`clip = "on"`** whenever zooming with `xlim`/`ylim` so diagonal segments terminate crisply right along the rectangular panel border instead of poking out into axis tick labels. Switch to **`clip = "off"`** whenever you attach outer clade brackets via `geom_seq_group_label(bracket = TRUE)` (as covered in `3.7.8`) so brackets and group names hovering above the top border or beside the right border render cleanly without getting sliced in half.

## Avoiding misleading zooms inside unequal comparisons {#unequal-zooms}

When comparing a `50 kb` viral genome against a `300 kb` plasmid, pairing `ratio = 1` with no zoom leaves the viral axis compressed into a thin ribbon near the bottom of the figure. A cleaner scientific approach is a **two-panel Fusion layout**: show the honest full-scale `ratio = 1` overview on the left so readers grasp true molecule sizes, and place a zoomed `xlim`/`ylim` panel targeting the conserved homologous region on the right so fine inversion breakpoints remain legible.

## Zooming without losing coordinate context {#context-tips}

Always keep numeric start and end ticks legible on both zoomed axes, and mention the exact window range inside the subplot title (e.g., `0–25 kb`) so readers never mistake a close-up for the complete chromosome. Because `coord_dotplot()` preserves original source coordinates across zoom ranges, copy-pasting the title bounds straight into a manuscript methods paragraph takes seconds.

## Troubleshooting zoom and aspect-ratio surprises {#zoom-troubleshoot}

- **Zoomed panel looks completely empty:** Verify both `xlim` and `ylim` are strictly increasing pairs (`c(min, max)`) in continuous axis units and actually overlap at least one match cell.
- **Group brackets above the top axis disappear:** Pass `clip = "off"` inside `coord_dotplot()`.
- **Plot shrinks dramatically when changing `ratio`:** Adjust `ggsave(width, height)` proportionally to match the canvas shape of `ratio`—a `10:1` ratio inside a square `6 × 6 in` box leaves tall empty bands above and below.
- **Multi-sequence dividers vanish:** Double-check you did not accidentally append `coord_fixed()` or `coord_cartesian()` after `coord_dotplot()`.

## Practical aspect-ratio defaults for journal columns {#journal-ratios}

A single-sequence self-dotplot or square `N × N` matrix pairs naturally with `ratio = 1` and a square export canvas such as `6 × 6 in` or `8 × 8 in` (add `0.8–1.2 in` extra width whenever a vertical identity legend sits on the right). For rectangular two-genome plots with `ratio = 1`, scale `width` and `height` to roughly mirror sequence lengths so whitespace stays calm and balanced on the printed page.

## Comparing `fit = "geometry"` versus label-aware fitting {#fit-modes}

By default, `coord_dotplot()` runs with `fit = "geometry"`, sizing the panel tightly around the sequence rectangles, gaps, and alignments so you enjoy maximum plot area for diagonals. When you add outer clade brackets (`geom_seq_group_label(bracket = TRUE)`) or unusually tall rotated axis titles, testing label-aware fitting together with `clip = "off"` helps protect outer ink from grazing the edge of the exported image without distorting `ratio = 1`.

## Computing exact cell coordinates before setting `xlim` and `ylim` {#cell-coords}

Inside a multi-sequence comparison, every sequence after the first sits shifted rightward or upward by the sum of preceding lengths plus `x_gap` (or `y_gap`). For instance, given lengths `c(64323, 32090, 57367)` and `x_gap = 4000`, the second sequence occupies `68324..100413` and the third begins at `104414`. Computing those cumulative offsets in three clean lines of R (or querying `map_ggchord_position()` at `source_position = 1` and `length`) eliminates guesswork when zooming straight into a single off-diagonal cell.

## Preserving identical slopes across overview and zoom panels {#paired-slopes}

Whenever you place a full-genome dot plot beside a zoomed breakpoint close-up inside a single multi-panel figure, keep `ratio = 1` on **both** panels! Readers rely on parallel `45°` visual memory as their eyes jump from Panel A to Panel B; altering `ratio` in only one panel breaks visual correspondence and makes an ordinary homologous segment suddenly look compressed or stretched across the zoom box.

## Using `expand = TRUE` selectively for sparse point plots {#expand-sparse}

The default `expand = FALSE` keeps coordinate frames crisp and mathematically flush with base `1` and base `L`, which looks cleanest inside multi-sequence matrices where cell boxes touch exact borders. On tiny teaching plots carrying only two or three dots right near coordinate `1` or `L`, toggling `expand = TRUE` injects modest breathing room so circle markers are never sliced into semicircles along the axis line.

## Choosing clean window sizes when zooming noisy k-mer fields {#zoom-kmer-clarity}

Zooming a `100 kb` dot plot down to a `5 kb` region spreads dense word hits across `20×` more screen space per base—suddenly exposing delicate gaps, tandem ladders, and SNP notches that vanished at whole-genome scale. Remember to bump `size` slightly upward (for example from `0.35` to `0.9`) and `alpha` slightly upward inside the zoomed panel so individual dots stay comfortably visible in print.

## Zooming asymmetrically to examine unequal indel spans {#asym-zoom}

Although full-genome comparisons favour square windows (`xlim` width equal to `ylim` width), inspecting a `2 kb` insertion inside a `10 kb` conserved block benefits from rectangular limits such as `xlim = c(20000, 32000), ylim = c(20000, 30000)`—still paired with `ratio = 1`! The diagonal enters smoothly at `45°`, jumps cleanly by `2 kb` across the insertion, and exits at `45°` with zero angle distortion.

## Documenting exact viewport bounds in supplementary scripts {#zoom-doc}

Never crop a dot plot visually in an external image editor to zoom in on a rearrangement: cropping slices off axis ticks, destroys coordinate traceability, and invites silent aspect-ratio distortion. Always perform every zoom directly inside `coord_dotplot(xlim = ..., ylim = ...)` so the exact nucleotide boundaries stay baked straight into your reproducible R code and appear crisply along the panel frame.

## Confirming `xlim`/`ylim` stay within valid finite increasing bounds {#zoom-validation}

Remember that `coord_dotplot()` validates both `xlim` and `ylim` as strictly increasing numeric pairs (`c(min, max)`). Never try reversing an axis by writing `xlim = c(25000, 0)`—that triggers an explicit validation error! Zoom strictly with ascending limits (`c(0, 25000)`), and reverse axis direction cleanly through `layout_dotplot(x_orientation = -1)` whenever flipped display order is truly needed.

## Checking zoomed tick clarity before finalizing print layouts {#zoom-ticks}

A tight zoom window spanning `18,450..21,100 bp` occasionally displays sparse automatic ticks or crowded edge labels right at the frame corners. Keep your zoom bounds cleanly rounded to intuitive intervals (such as `0..25,000` or `20,000..40,000`) whenever the biological breakpoint sits comfortably inside—readers immediately orient themselves along round `kb` numbers without squinting at irregular endpoints.
