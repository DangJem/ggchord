A downward-sloping diagonal on a dot plot can arise from two completely different causes: a **biological reverse-strand inversion** (`strand2 = "-"`) or a **reversed display axis** (`y_orientation = -1`). Separating the two in both your data and your layout code keeps every comparative figure scientifically unambiguous.

## Reverse an axis without altering source strand {#flip}

Start from the exact positive-strand HSP used in `3.7.1` (`A 20–40` matched to `B 30–50`, both strands `"+"`), which originally climbed from `(20, 30)` to `(40, 50)`. Passing `y_orientation = -1` inside **`layout_dotplot()`** reverses only the vertical tick direction, turning that exact same positive-strand match into a *downward* line on screen while leaving `strand` and `strand2` completely untouched.

{{example:dotplot-flip-axis}}

Flipping only `x_orientation = -1` also turns a positive-strand match downward (tilting left-to-right opposite to the natural reading flow). Flipping **both** `x_orientation = -1` and `y_orientation = -1` rotates the entire plane by `180°`, so the segment rises once again—though base `1` now sits in the top-right corner instead of the bottom-left. That is why every caption and reader audit must inspect both axis tick directions together.

## Exact `layout_dotplot()` arguments and true units {#orders}

Verified directly against `R/layout-sequence.R`, **every gap argument inside `layout_dotplot()` uses source coordinate units (`bp` or `aa`), never proportional fractions of the canvas.** Older notes mistakenly described `x_group_gap` as a fraction such as `0.08`; in current `ggchord`, passing `0.08` on a `50,000 bp` phage matrix yields an invisible sub-base sliver. Supply real source-unit numbers such as `x_gap = 4000` and `x_group_gap = 18000`:

| Argument | Exact unit / type | What it controls |
| --- | --- | --- |
| `x_order`, `y_order` | Character vector of `seq_id` | Display order along query (X) and subject (Y) axes |
| `x_orientation`, `y_orientation` | `1` or `-1` (scalar or named by `seq_id`) | Forward or reversed display direction per sequence |
| `x_gap`, `y_gap` | **Source units (`bp` or `aa`)** | Space inserted between neighbouring sequences on the same axis |
| `x_group_by`, `y_group_by` | `seq_groups(...)` | Clade or species grouping along X / Y |
| `x_group_gap`, `y_group_gap` | **Source units (`bp` or `aa`)** | Extra gutter replacing boundary gaps between groups |

Notice how clean that validation rule is: negative or non-finite values for `x_gap`, `y_gap`, `x_group_gap`, or `y_group_gap` halt immediately with an explicit error (`Dotplot gaps must be nonnegative finite numbers`). Changing order, orientation, or gaps reshapes only the page layout while preserving every original sequence name and coordinate unaltered.

## Reorder sequences and tune source-unit gaps {#reorder-gaps}

Watch how dramatically reordering and changing source-unit gaps reshape a three-sequence matrix (`S1 = 100 bp`, `S2 = 60 bp`, `S3 = 80 bp`). On the left, `x_gap = 5, y_gap = 5` keeps the three cells tightly framed; on the right, switching to `c("S3", "S1", "S2")` and widening gaps to `35 bp` opens unmistakable visual lanes between blocks while keeping every diagonal exactly inside its own true coordinate bounds.

{{example:dotplot-order-gaps}}

Choose `x_gap` and `y_gap` roughly around **`5–12%` of your average sequence length** as a practical starting rule: on `100 bp` teaching demos, `5–15 bp` works cleanly; on `50–80 kb` phage genomes, `4,000–12,000 bp` prevents neighbouring accession labels at the top edge from colliding; on multi-megabase chromosomes, scale up proportionally to `200,000–500,000 bp`.

## Flip a single sequence with named `seq_id` orientation vectors {#named-orientations}

When assembling draft contigs, it is common for **one** contig out of four to enter the FASTA file reverse-complemented relative to the finished reference. Instead of flipping the entire axis, pass a **named vector** such as `x_orientation = c(Chr1 = 1, Chr2 = -1)` inside `layout_dotplot()`. Only `Chr2` reverses along the horizontal axis while `Chr1` remains forward—exposing straight away how flipping one column turns a falling line back into a rising diagonal aligned with its neighbours.

{{example:dotplot-axis-orientations-named}}

## Independent X versus Y ordering for asymmetric comparisons {#asymmetric-order}

You never have to place the exact same sequence list on both axes. For an asymmetric reference-versus-assembly dot plot, set `x_order` to your finished chromosome order and `y_order` to the matching scaffold order that traces the cleanest staircase from bottom-left to top-right. Keep `x_orientation` and `y_orientation` documented explicitly in your plotting script (or inside the figure caption) so collaborators never confuse display reorientation with editing the raw FASTA file.

## Common axis errors and how to fix them fast {#axis-troubleshoot}

- **Tiny invisible gap after setting `x_group_gap = 0.08`:** Remember `x_group_gap` uses **source units (`bp` / `aa`)**, not axis fractions! Multiply your intended gap width by the typical sequence length (e.g., `18000` on `50 kb` phages).
- **Error `Dotplot orientation must be 1 or -1`:** Replace logical flags (`TRUE`/`FALSE`) or strings (`"+"`/`"-"`) with numeric `1` or `-1`.
- **Top sequence labels overlap on a crowded 4×4 matrix:** Increase `x_gap` in source units (for example from `4000` to `12000–18000`) or export slightly wider in `ggsave()`.
- **Downward diagonal disappears from view after flipping orientation:** Verify the sequence name inside `x_orientation = c(...)` matches `seq_id` verbatim, and double-check that your zoom window (`xlim`/`ylim`) still covers the reoriented cell coordinates.

## Why keeping canonical ascending source bounds always wins {#ascending-discipline}

When you build a multi-figure manuscript combining a dot plot (`coord_dotplot()`), a collinear alignment (`coord_collinear()`), and a circular plasmid overview (`coord_circular()`), every view reads the exact same `links` table cleanly only because `start <= end`, `start2 <= end2`, and strand polarity never get baked into swapped endpoints. Treating `layout_dotplot()` strictly as a reversible *camera angle* over immutable data prevents silent sign-flip bugs across figures.

## Diagnosing double-flips when both axes reverse simultaneously {#double-flip}

Suppose a collaborator hands you a dot plot displaying a clean rising line from bottom-left to top-right. Most readers reflexively declare “forward collinearity”—yet if `x_orientation = -1` *and* `y_orientation = -1` are both active, a positive-strand match flips twice and still points upward! Always scan the smallest and largest tick values at the corners of each panel: true standard forward orientation places `(1, 1)` at the bottom-left and `(L_x, L_y)` at the top-right.

## Using `x_order` and `y_order` as a clean scaffold-scaffolding workflow {#scaffold-order}

When evaluating a brand-new de novo genome assembly against a finished reference, raw contigs arrive sorted arbitrarily by length (`contig_01`, `contig_02`, ...). Plotting them as-is scatters rising and falling segments randomly across the square. Iteratively permuting `y_order` and toggling named `y_orientation` values (`c(contig_03 = -1, contig_07 = 1)`) lets you visually order and orient every draft contig along a clean diagonal staircase—without touching or editing a single base in your raw assembly FASTA.

## Scaling `x_gap` and `y_gap` smoothly from plasmids to chromosomes {#gap-scaling}

Because `x_gap` and `y_gap` are interpreted strictly in **source coordinate units**, switching datasets requires scaling gaps proportionally to molecule size. As a dependable rule of thumb across projects, test `x_gap = 0.08 * median_len` first and then refine visually around axis labels: on `100 bp` synthetic sketches, `5–15 bp` works cleanly; on `5 kb` plasmids, `400–600 bp` opens crisp cell borders; on `50–80 kb` phages, `4,000–12,000 bp` keeps top labels apart; and on `4 Mb` bacterial genomes, `250,000–450,000 bp` prevents neighbouring accession names from crowding.

## How named `seq_id` vectors protect you against row-shuffling bugs {#named-orientation-safety}

While `layout_dotplot()` accepts a scalar or positional orientation vector matching sequence order, naming every element explicitly (`x_orientation = c(Chr1 = 1, Chr2 = -1)`) eliminates silent bugs whenever you later reorder `x_order` or drop a draft contig during revision. If `Chr2` moves from slot `2` to slot `4`, the `-1` flip travels right along with `Chr2` instead of accidentally flipping an innocent neighbour.

## Auditing `x_group_gap` against `x_gap` in multi-clade matrices {#gap-ratio-audit}

Remember that `x_group_gap` replaces `x_gap` strictly at boundaries where two neighbouring sequences belong to different groups—it does *not* add on top of `x_gap`. Therefore, setting `x_group_gap = 5000` when `x_gap = 5000` yields zero visual distinction between clades! Always pick `x_group_gap` at least **`3×` wider** than `x_gap` (such as `x_gap = 5000` and `x_group_gap = 18000`) so clade divisions stand out instantaneously without squinting.

## Checking orientation consistency across multi-panel manuscripts {#orient-manuscript}

When a manuscript presents three consecutive dot-plot panels comparing wild-type, mutant, and complemented genomes, keep the reference chromosome on the horizontal axis increasing left-to-right across every panel. Shifting the reference onto the vertical axis halfway through a paper forces readers to mentally transpose diagonals unnecessarily and increases the risk of misreading an insertion as a deletion.

## Inspecting gap visuals before final vector export {#gap-export-qa}

On dense multi-sequence panels, narrow gaps look clean on a wide desktop screen yet collapse into cramped double lines once scaled down to a single journal column. Always export one draft at your exact target width and verify that `1` and the preceding sequence's final length `L` stay separated by visible white space on both axes.
