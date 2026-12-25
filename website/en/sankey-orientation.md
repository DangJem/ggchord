By default, `coord_sankey()` renders **vertical mirrored columns** (`axis = "y"`): the query bank runs downward on the left and the subject bank runs downward on the right. Yet landscape journal pages, wide slide decks, and multi-panel figures frequently read much better across **horizontal mirrored banks** (`axis = "x"`). Combining `axis = "x"` with `layout_sequences(order = ..., orientation = ..., length_mode = ...)` gives you full editorial control over flow axis, sequence ordering, per-sequence reversal, and honest length scaling—without altering a single coordinate in your source tables.

## Flip between vertical columns (`axis = "y"`) and horizontal banks (`axis = "x"`) {#axis}

Compare the exact same three-sequence comparison projected vertically (`axis = "y"`) on the left and horizontally (`axis = "x"`) on the right:

{{example:sankey-axis-compare}}

Trace three critical geometric rules preserved across both projections:

- **Query and subject roles map identically:** Under `axis = "y"`, queries sit on the **left** and subjects sit on the **right**, with ribbons flowing left-to-right. Under `axis = "x"`, queries sit along the **top** and subjects sit along the **bottom**, with ribbons flowing top-to-bottom.
- **Canonical instance prefixes NEVER rename:** Even in horizontal `axis = "x"` mode, query copies keep the exact prefix **`"left:<seq_id>"`** and subject copies keep **`"right:<seq_id>"`**. That guarantees your per-bank filtering code works identically regardless of whether you choose vertical or horizontal layout.
- **Column gap rotates with the corridor:** On `axis = "y"`, `column_gap` measures horizontal millimetre clearance between the left and right columns (`38 mm` here). On `axis = "x"`, `column_gap` measures vertical millimetre clearance between the top and bottom banks (`28 mm` here)—so wide landscape panels often look tightest and cleanest with slightly smaller `column_gap` (`24–36 mm`).

Choose `axis = "y"` whenever your accessions carry **long horizontal product descriptions** or **dense flanking gene labels** (`case-sankey.R` fits 16 full CDS descriptions effortlessly on a tall `12 × 16 in` canvas). Choose `axis = "x"` whenever you are embedding a **wide banner comparison across a two-column journal page** or a `16:9` presentation slide where vertical height is scarce.

## Reorder mirrored rows and reverse orientation with named vectors {#order-flip}

In real comparative datasets, crossing ribbons frequently happen simply because one sequence was deposited on the reverse strand in GenBank, causing `A 15–40` to cross diagonally down to `B 55–80` while `B 15–35` crosses back up to `C 20–40`. Inside **`layout_sequences()`**, **`orientation`** flips any sequence upside down (`-1`) on **both** mirrored banks simultaneously while preserving authentic `1..L` tick numbers:

{{example:sankey-order-flip}}

Inspect three details on the **right** panel compared against the default left panel:

1. **Both ribbons untangle into clean parallel flows:** Setting `orientation = c(A = 1, B = -1, C = 1)` reverses **B**'s arrowhead upward on both the query and subject columns simultaneously. Now `B 55–80` faces `A 15–40` directly across the corridor, and `B 15–35` aligns seamlessly beside `C 20–40`.
2. **Tick labels remain faithful to source coordinates:** **B**'s linear ruler still prints `55..80` and `15..35`—never re-indexed to `L - pos + 1`—so readers can cross-check any locus directly against the raw BLAST or GFF3 file.
3. **Always key `orientation` by `seq_id`:** Passing an unnamed vector `c(1, -1, 1)` binds `-1` positionally to slot 2. If you later test a different `order`, the reversal silently jumps onto another genome. Keying by exact `seq_id` eliminates that silent mismatch forever.

## Compare proportional bank lengths against equal-length scaling {#length-mode}

When one genome is four times longer than a partner plasmid (`Long = 200 bp`, `Med = 100 bp`, `Short = 50 bp`), proportional scaling compresses `Short` down to a quarter the height of `Long`, squeezing ticks and gene arrows tight. Switching to **`layout_sequences(length_mode = "equal")`** stretches all three molecules to identical visual length on both banks while keeping true `1..L` ticks intact:

{{example:sankey-length-mode}}

Read both panels honestly before deciding which scaling belongs in print:

- **Left (`length_mode = "proportional"`):** Identical `25 bp` matches (`Long 20–44` → `Med 10–34` and `Long 110–134` → `Short 10–34`) measure the **exact same vertical thickness** on both banks. Physical length dictates ink directly.
- **Right (`length_mode = "equal"`):** Because `Short` stretches `4×` to match `Long`, its `25 bp` match spans nearly half of the entire `Short` bar (`25 / 50`) while occupying only one eighth of `Long` (`25 / 200`). Whenever selecting `length_mode = "equal"`, state that explicitly in your figure legend so readers never confuse relative ribbon fraction with absolute base span.

## Practical four-step workflow for Sankey orientation {#orientation-workflow}

Follow this sequence when preparing a new Sankey comparison so layout choices stay clean and predictable:

1. **Pick `axis` to match your target canvas aspect ratio:** Tall figures (`width < height`) and text-heavy CDS labels favour `axis = "y"`; wide banners (`width > height`) and slide decks favour `axis = "x"`.
2. **Untangle with `order` and named `orientation` vectors:** Flip predominantly reverse-strand genomes to `-1` and place strongest homologous neighbours adjacent inside each bank (or run `suggest_sequence_layout()`, covered in `3.5.11`).
3. **Select `length_mode` honestly:** Keep `"proportional"` whenever molecular lengths sit within roughly `5×` or size difference itself matters scientifically; switch to `"equal"` only when a small plasmid needs readable annotation room, and note the rescaling clearly in your caption.
4. **Tune `column_gap` *after* choosing `axis` and `length_mode`:** Corridor width in millimetres feels much tighter horizontally than vertically; check a rendered preview at your exact journal export size before locking final `column_gap`.

## Reference table of orientation and scaling controls {#orientation-table}

| Control | Function | Default / options | Alters source data? |
| --- | --- | --- | :---: |
| `axis` | `coord_sankey()` | `"y"` (left/right) / `"x"` (top/bottom) | No (rotates corridor) |
| `column_gap` | `coord_sankey()` | Positive `mm` scalar (auto by default) | No (widens flow corridor) |
| `order` | `layout_sequences()` | Complete character vector of `seq_id` | No (reorders both banks together) |
| `orientation` | `layout_sequences()` | `1` / `-1` (named by `seq_id`) | No (ticks stay `1..L`) |
| `length_mode` | `layout_sequences()` | `"proportional"` / `"equal"` | No (visual span scaling only) |
| `fit`, `clip` | `coord_sankey()` | `"geometry"` / `"labels"`, `"on"` / `"off"` | No (expands outer margins) |

## Understanding why `fit = "labels"` protects both banks equally {#symmetric-fit}

In `coord_sankey()`, outer labels hang on **both** opposite edges of the plot (left and right flanks for `axis = "y"`, or top and bottom flanks for `axis = "x"`). When `fit = "labels"` is active, `ggchord` explicitly computes **symmetric margin budgets** across both mirrored columns so a single unusually long gene description on the left column cannot consume all available horizontal space and crush the right column's labels off the canvas.

## Diagnosing orientation and rotation pitfalls {#orientation-troubleshoot}

- **Instance filtering breaks after switching to `axis = "x"`:** Keep using **`"left:<seq_id>"`** (top query bank) and **`"right:<seq_id>"`** (bottom subject bank)—do *not* guess `"top:"` or `"bottom:"`.
- **Reordering `order` flips the wrong sequence:** Check whether `orientation` used an unnamed vector `c(1, -1, 1)` instead of a named vector keyed by exact `seq_id`.
- **Labels on a wide `axis = "x"` strip clip at the right margin:** Ensure `coord_sankey(axis = "x", fit = "labels", clip = "off")` is set and reduce `gap` slightly so three horizontal sequences fit comfortably inside your export width.
- **Equal-length ribbons look misleadingly wide on short plasmids:** Remind readers in the caption that `length_mode = "equal"` rescales each molecule independently, or crop the long genome to its homologous locus with `layout_sequences(windows = ...)` (covered in `3.5.5`).

## Comparing Sankey `axis = "x"` against `coord_collinear()` {#sankey-x-vs-collinear}

Beginners inspecting a horizontal Sankey diagram (`coord_sankey(axis = "x")`) often wonder how it differs from a two-row collinear synteny figure (`coord_collinear()`). The distinction is fundamental and structural:

- **Every sequence appears on *both* banks in `coord_sankey(axis = "x")`:** Three genomes (`A`, `B`, `C`) sit side by side along the **top** query bank and *again* side by side along the **bottom** subject bank. That makes `A → A` self-repeats and `B → A` reciprocal hits effortless to visualize simultaneously without stacking six separate rows.
- **`coord_collinear()` draws every sequence *once*:** Three genomes stack vertically as three independent horizontal rows, aligning ordered gene clusters directly underneath one another—far better when strict conserved synteny across `4–8` genomes matters more than separating query and subject roles.

## Coordinating orientation across multi-panel comparative figures {#multi-panel-orient}

When publishing a companion figure combining a **chord ring** (`coord_chord()`), a **spokes star** (`coord_spokes()`), and a **mirrored Sankey view** (`coord_sankey()`) built from the identical phage dataset, keep `order` and named `orientation` vectors inside one shared R list (`layout_cfg`). Passing the exact same `layout_sequences(order = layout_cfg$order, orientation = layout_cfg$orientation)` across all three panels guarantees that flipping `OQ646790.1` once updates every panel consistently—preventing contradictory arrow directions that confuse reviewers reading across sub-figures A, B, and C!

## Choosing physical export ratios for `axis = "y"` versus `axis = "x"` {#export-ratios}

Plan `ggsave()` dimensions right alongside `axis`: vertical `axis = "y"` comparisons carrying `3–5` sequences and outer CDS labels read naturally on **portrait canvases** (`width:height` around `3:4`, such as `12 × 16 in` in `case-sankey.R`), whereas horizontal `axis = "x"` banners carrying `2–4` sequences read naturally on **wide landscape canvases** (`2:1` to `12:5`, such as `10 × 4.5 in`). Picking the right aspect ratio first eliminates half of all label-crowding complaints before you even touch font size.
