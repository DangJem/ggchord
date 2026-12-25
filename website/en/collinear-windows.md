Complete bacterial chromosomes, prophages, and viral genomes often span tens of kilobases to megabases, yet the homologous locus carrying your story may cover only a compact region. Showing the entire length squeezes that operon into an unreadable sliver, while physically slicing the reference down to `1..360` destroys original GenBank, GFF3, and BLAST coordinates.

`coord_collinear()` solves this cleanly through **display windows** inside `layout_sequences(windows = ...)`. Windows show exact subsets of a registered full reference without renumbering a single base—and in linear mode, multiple windows can even share one horizontal display row via **`row_id`** and **`segment_gap`**.

## Crop a focus window while preserving original coordinates {#window-crop}

Every window row declares **`instance_id`** (unique across the figure), **`seq_id`** (the registered full reference), and ascending **`start`** / **`end`** bounds inside `1..L`.

Below, the **left** panel shows full lengths for **A** (`1000 bp`) and **B** (`800 bp`). The **right** panel crops **A** down to `120–480` while keeping **B** full length (`1–800`), and marks the omitted flanking DNA automatically with `geom_seq_break(shape = "double_slash")`:

{{example:collinear-window-crop}}

Verify all three rules directly on the **right** panel:

1. **Original coordinate ticks stay intact:** **A** begins at `120` and ends at `480`—never reset to `1..361`. The ribbon joining `A 180–340` and `B 220–380` still anchors to exact source coordinates.
2. **Zoom improves annotation resolution:** Omitting `1..119` and `481..1000` widens the homologous match horizontally across the entire row.
3. **Never fake a break mark on an uncropped sequence:** `geom_seq_break()` automatically locates genuine truncation boundaries created by `windows`. Placing a break symbol on a complete `1..L` molecule misleads readers into thinking DNA was deleted.

## Share one horizontal display row across two windows with `row_id` and `segment_gap` {#segment-gap}

A signature capability exclusive to `coord_collinear()` is placing **multiple non-contiguous windows of the same genome on one single horizontal row**. Add a **`row_id`** column assigning both `A_left` (`1..320`) and `A_right` (`650..1000`) to `"RowA"`, and control the physical horizontal spacing between them with **`segment_gap`** (in `mm`):

{{example:collinear-segment-gap}}

Notice the crisp visual honesty:

- Red `shape = "zigzag"` break marks appear *exclusively* at the omitted internal junction (`320` and `650`), never at true outer ends (`1` and `1000`) and never on uncropped `B_full`.
- Because `A_left` and `A_right` share the same reference `seq_id = "A"`, the link layer explicitly passes **`instance_id`** and **`instance_id2`**, and the custom label layer binds `aes(seq_id = seq_id, instance_id = instance_id, label = instance_id)` from `data = wins`.
- If you pass `segment_gap` without any repeated `row_id` sharing a Collinear display row, `ggchord` stops immediately with a clear contract message.

## Display the same reference twice with opposite orientations {#instances}

Because every row of `windows` owns its own `instance_id` and optional **`orientation`** (`1` or `-1`), you can place a forward copy (`A_copy1`) above **B** and a reversed copy (`A_copy2`) below **B**—without duplicating **A** in your source sequence table:

{{example:collinear-repeated-instances}}

Follow the two coloured ribbons:

- `A_copy1` (`orientation = 1`) connects `A 15–35` down to `B 10–30`.
- `A_copy2` (`orientation = -1`) flips its arrow left and connects `A 60–80` up to `B 45–65`.

Remember the core provenance rule: **visual duplication never implies biological duplication**. Always compute summary counts, gene totals, and match statistics against the unique source rows in `reference`, never across repeated display instances.

## Focus real bacteriophages on a homologous locus {#real-window}

Apply windows directly to two real phages from `genome_comparison_example`: **MT108731.1** (`64,323 bp`) and **MT118296.1** (`32,090 bp`). We register both true complete lengths, crop `MT108731.1` to `20,000–55,000 bp` and `MT118296.1` to `1,000–32,090 bp`, retain high-identity HSPs (`>= 85%`) whose endpoints lie inside those windows, and mark genuine cropped edges with `geom_seq_break(shape = "double_slash")`:

{{example:collinear-real-locus-window}}

Notice how `MT118296.1`'s right end (`32,090`) stays break-free because it reaches the real end of the genome, whereas its cropped left end (`1,000`) and both cropped ends of `MT108731.1` (`20,000` and `55,000`) carry double-slash markers automatically.

## Separating source coordinates, display windows, and row layout {#coordinate-tiers}

To work confidently with complex multi-window linear figures—such as displaying two separated operons from one bacterial chromosome alongside a complete plasmid—remember that `ggchord` keeps **three independent coordinate tiers** strictly separated:

1. **Source reference (`1..L`):** Registered once inside `ggchord(ref, aes(...))`. Your raw GFF3 annotations, BLAST alignments, depth profiles, and FASTA lengths remain untouched in true biological coordinates; zooming never rewrites any source table.
2. **Display window (`windows` row):** Selects an ascending closed span `[start, end]` inside `1..L`, assigns a unique **`instance_id`**, optionally groups multiple windows onto one horizontal track via **`row_id`**, and optionally sets its own display **`orientation`** (`1` forward, `-1` reversed). One genome can contribute both a forward left arm and a reversed right arm on the same figure without duplicating source rows.
3. **Canvas display position (`x`, `y`):** Computed automatically from the total displayed span across all visible windows (respecting `gap`, `segment_gap`, and `align` / `anchor`). Whenever QA or custom overlays need to convert between coordinate tiers, call `map_ggchord_position(..., from = "source", to = "display")` with `source_seq_id` and `source_position` (adding `source_instance_id` when a reference appears more than once).

## Practical checklist when combining windows with `geom_gene()` and tracks {#window-checklist}

- **Choose `focus_ggchord_data()` for clean edge trimming:** When an interval crosses a window boundary partially, decide deliberately whether to keep only fully contained features (strict filtering via `dplyr::filter()`) or trim overhanging edges cleanly with `focus_ggchord_data(x, loci, boundary = "trim")`. Trimmed features preserve source provenance while avoiding misleading overhanging bars past a break mark.
- **Keep break styles consistent across a figure:** Choose one crisp symbol—`"double_slash"` for classic publications, `"zigzag"` for wide `"band"` backbones, or `"slash"` for dense multi-segment rows—and reuse it consistently across every panel in the manuscript. Never mix `"zigzag"` and `"slash"` inside the same panel unless they denote different biological meanings explained in the caption.
- **Watch `segment_gap` spacing next to endpoint ticks:** Whenever two windows share one `row_id`, leave at least `segment_gap = 12–16 mm` so the right endpoint tick of the left segment (for example `320`), both break marks, and the left endpoint tick of the right segment (`650`) stay completely legible with generous breathing room.
- **Audit summary counts against source records:** Never report `2` genomes or double-count genes when `A_copy1` and `A_copy2` merely display the same source sequence twice. Always calculate manuscript numbers directly from `ref`, unfiltered `hits`, or `focus_ggchord_data()` provenance tables.

## Window boundary rules and error diagnostics {#window-errors}

| Situation | Recommended `windows` setup | Break marks |
| --- | --- | --- |
| Zoom one homologous locus per genome | One row per genome with `start > 1` or `end < length` | Automatic at cropped ends only |
| Omit an empty central region on one horizontal row | Two rows sharing `seq_id` and `row_id`, set `segment_gap` | Automatic at internal omission junction |
| Compare forward and reversed copies of one genome | Two rows with distinct `instance_id` and `orientation` (`1`/`-1`) | None when full `1..L` is displayed |
| Group distinct complete genomes with extra space | Do **not** use `windows`; use `seq_groups()` + `group_gap` | Never place breaks on uncropped genomes |

- **Out-of-bounds window error:** Setting `end = 36000` on a `32090` bp sequence triggers `Layout windows must lie within a known complete reference`. Verify exact lengths in `seqs$length` first.
- **Ambiguous endpoint error:** Whenever one `seq_id` appears in multiple `windows` rows, every link, gene, label, and track layer referencing it must supply `instance_id` (and `instance_id2` on links).
- **Trimming partially overlapping features:** Use `focus_ggchord_data(x, loci, boundary = "trim")` to clip intervals cleanly at window edges while retaining original source evidence and coordinates.

## Common real-world window workflow: overview + zoom pair {#window-workflow}

In publication manuscripts, one single figure rarely satisfies both macro context and base-level clarity simultaneously. The cleanest pattern is pairing a **full-length overview strip** (showing where the homologous island sits across complete `64 kb` genomes) directly above a **multi-window zoomed strip** focusing tightly onto `20,000–55,000 bp` with `geom_seq_break(shape = "double_slash")` and legible CDS labels. Because both panels share the exact same registered `seqs`, `hits`, and `genes` objects—differing solely in `layout_sequences(windows = ...)`—nothing drifts out of sync when you revise filters or colour palettes.

### Note on combining `windows` with `row_id` and `align`

When one row splits into two segments (`A_left` and `A_right` sharing `row_id = "RowA"`), remember that `coord_collinear(align = "start")` lines up the *outer left edge* of that combined row with neighbouring rows while leaving internal `segment_gap` untouched. Avoid pairing `placement = "shared"` with multi-segment rows because the skipped coordinates invalidate a single continuous global ruler.
