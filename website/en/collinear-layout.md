Once you have more than two linear rows, the default stack—top-to-bottom order, forward orientation, uniform spacing, proportional scaling, and left-edge alignment—rarely yields the cleanest figure on the first try. Conserved blocks may cross unnecessarily, one clade may need wider breathing room, or a tiny plasmid may vanish next to a long phage.

`ggchord` separates sequence arrangement from coordinate projection cleanly: **`layout_sequences()`** handles `order`, `orientation`, `gap`, `segment_gap`, and `length_mode`, while **`coord_collinear()`** controls `axis`, `align`, `anchor`, `curvature`, `fit`, and `clip`. None of these settings alter your source data or renumber a single coordinate.

## Reorder rows and flip orientation to untangle crossings {#order-flip}

In real comparisons, many crossing ribbons come from an arbitrary row order or a reverse-complemented assembly. Flipping one row with **`orientation = c(A = 1, B = -1, C = 1)`** (always keyed by `seq_id`!) turns its ruler backward while preserving every original coordinate number:

{{example:collinear-order-flip}}

Trace the **right** panel carefully:

1. **Both ribbons untangle cleanly:** Flipping **B** swaps its `1` and `80` ends, placing `B 55–75` right beneath `A 15–35` and `B 15–35` directly above `C 15–35`.
2. **True source coordinates stay intact:** B's tick ruler still reads `55..75`—never `L - pos + 1`—so readers can verify any locus straight back against the original FASTA or GFF3 file.
3. **Why named vectors matter:** Passing an unnamed vector `orientation = c(1, -1, 1)` binds `-1` to whichever sequence happens to sit in slot 2. If you later reorder rows inside `order`, the flip silently migrates to the wrong genome. Always key `orientation` by `seq_id`.

## Use uniform or per-row named gaps {#gaps}

Inside `coord_collinear()`, **`layout_sequences(gap = ...)`** controls the vertical spacing between adjacent rows in **physical millimetres (`mm`)**—not degrees like `coord_chord()`, and not base pairs! A scalar (`gap = 14`) spaces every row equally.

When one pair of genomes belongs tightly together while a third represents an outgroup (or carries tall outer gene labels and quantitative tracks), pass a named vector specifying the physical gap **immediately after each sequence**:

{{example:collinear-named-gaps}}

On the **right**, `gap = c(A = 6, B = 28)` pulls **A** and **B** closely together as a focal pair while opening a generous `28 mm` corridor above **C**. Because millimetre units stay fixed across canvas changes, a `14 mm` ribbon corridor looks identical whether each sequence spans `100 bp` or `100 kb`.

## Compare proportional lengths against equal row widths {#length-mode}

When comparing a `200 bp` fragment beside a `50 bp` molecule (or a `60 kb` phage beside a `15 kb` plasmid), the default `length_mode = "proportional"` renders the shorter sequence at one quarter of the horizontal width. Switching to **`length_mode = "equal"`** stretches every row to identical visual width while keeping each row's true `1..L` tick marks:

{{example:collinear-length-mode}}

Read both panels honestly before choosing `equal` in a paper:

- **Left (`proportional`):** The exact same `25 bp` match (`Long 20–44` ↔ `Short 10–34`) occupies the **exact same horizontal width** on both rows, producing a parallel vertical band.
- **Right (`equal`):** Because `Short` expands 4× horizontally to match `Long`, the identical `25 bp` match fans dramatically outward—covering half of `Short` (`25 / 50`) versus only one eighth of `Long` (`25 / 200`). Whenever using `length_mode = "equal"`, always state that choice explicitly in the figure caption so readers do not confuse visual width with absolute base length.

## Align unequal rows by `"start"`, `"center"`, or `"end"` {#align}

When `length_mode = "proportional"` is active and rows have different lengths, **`coord_collinear(align = ...)`** chooses how rows line up horizontally relative to one another:

- **`align = "start"`** (default): aligns the left edge of every row cleanly along one vertical baseline—best when every sequence shares a biological start (`1 bp`).
- **`align = "center"`**: centers shorter rows symmetrically beneath longer references—ideal for symmetric operon comparisons.
- **`align = "end"`**: aligns right edges together—handy when comparing variable-length 5′ truncations sharing a conserved 3′ terminus.

{{example:collinear-align-modes}}

When you want rows aligned on an *internal homologous gene* instead of an outer edge or midpoint, move up to `coord_collinear(anchor = ...)` covered in the very next lesson.

## Practical four-step sequence for tuning linear layouts {#recipe-tips}

Adjusting a crowded collinear figure goes much faster when you follow a predictable order instead of tweaking spacing before crossings are gone:

1. **Set `order` and `orientation` first:** Place closely related genomes on adjacent rows and flip predominantly reverse-strand genomes to `-1`. That eliminates most unnecessary ribbons crossing mid-panel.
2. **Pick `length_mode` to fit your scientific claim:** Stay on `"proportional"` whenever physical sizes are comparable (roughly within `5×`) or size difference matters biologically. Switch to `"equal"` only when a small plasmid needs readable annotation space beside a huge chromosome.
3. **Choose `align` (or `anchor`) before tweaking `gap`:** Decide whether rows should line up on `"start"`, `"center"`, `"end"`, or a shared marker gene first—changing alignment later shifts which tick labels sit above one another.
4. **Size `gap` in physical millimetres for the busiest row:** Compact overview ribbons need only `10–14 mm`, whereas rows combining strand-separated CDS lanes, elbow-leader labels, and an outer quantitative track usually breathe best at `22–32 mm`.

| Parameter | Function | Unit / values | Mutates source data? |
| --- | --- | --- | --- |
| `order` | `layout_sequences()` | Complete character vector of `seq_id` | No (row display order only) |
| `orientation` | `layout_sequences()` | `1` / `-1` (named by `seq_id`) | No (ticks stay in `1..L`) |
| `gap` | `layout_sequences()` | Physical `mm` (scalar or named) | No (vertical spacing between rows) |
| `segment_gap` | `layout_sequences()` | Physical `mm` (multi-window rows) | No (horizontal gap inside a row) |
| `length_mode` | `layout_sequences()` | `"proportional"` / `"equal"` | No (horizontal width scaling only) |
| `align` | `coord_collinear()` | `"start"`, `"center"`, `"end"` | No (horizontal row justification) |
| `fit`, `clip` | `coord_collinear()` | `"geometry"` / `"labels"`, `"on"` / `"off"` | No (panel margin measurement) |

## Understanding physical `mm` spacing versus genome coordinate units {#units-and-resize}

One of the most common surprises when resizing a linear figure from a notebook preview (`240 × 150 mm`) to a journal single- or double-column PDF (`180 × 105 mm`) is understanding **which dimensions stretch and which stay fixed**:

- **Horizontal span scales with the panel width:** A `100 kb` genome automatically expands or contracts to fit whatever horizontal panel width remains after margins, legends, and left-hand row labels.
- **`gap`, `segment_gap`, backbone `thickness`, gene lane `clearance`, and label `padding` stay fixed in physical millimetres:** Setting `gap = 18` gives you an exact `18 mm` vertical ribbon corridor on both a laptop preview and a printed journal page. That is why a `5`-row figure needs at least `110–130 mm` of total PDF height when every row carries a `18–22 mm` corridor—squeezing five generous rows into a `60 mm` tall PDF leaves zero vertical room for ribbons!

## Common layout pitfalls and fast fixes {#layout-troubleshoot}

| Symptom | Root cause | Clean fix |
| --- | --- | --- |
| Flipping `order` reverses the wrong genome | Used an unnamed `orientation = c(1, -1, 1)` vector | Always name `orientation` by exact `seq_id` |
| Setting `gap = 15` gives tiny or giant whitespace | Confused `coord_chord()` degrees with `coord_collinear()` `mm` | In collinear plots, start at `gap = 12–18` (`mm`) and scale up for tracks |
| Ribbons fan awkwardly on a `10:1` plasmid-chromosome pair | Switched silently to `length_mode = "equal"` | State `equal` explicitly in caption, or crop the chromosome via `windows` |
| `align = "center"` misaligns a conserved marker gene | Flanking regions differ asymmetrically across strains | Switch to `coord_collinear(anchor = ...)` (next lesson) |
| Error complaining about `segment_gap` | Passed `segment_gap` with one window per row | Use `segment_gap` only when multiple windows share one `row_id` |

## Always finish labelled linear strips with `fit = "labels"` and `clip = "off"` {#fit-clip}

Left-edge accession names, right-edge `3'` polarity tags, and outer elbow-leader callouts extend beyond the bare sequence backbones. Pairing `coord_collinear(fit = "labels", clip = "off")` measures rendered text boxes automatically at the active export size so no label gets sliced off at the panel border. When comparing two collinear figures side by side in a multi-panel publication layout, lock matching `plot.margin` values so both panels keep identical left-edge alignment and crisp breathing room.

### Choosing a repeatable layout recipe across figures

When a paper contains three related synteny figures—say a whole-phage overview, a zoom of the structural cassette, and a second comparison of mutant isolates—keeping the exact same **`order`**, **`orientation`**, and **`gap`** ratio across all three helps readers build an immediate spatial map. Even better, store `row_order <- c(...)` and `row_ori <- c(...)` as shared vectors at the top of your analysis script so every panel updates in lockstep if you ever swap one genome for a newer assembly.
