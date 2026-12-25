Real genomes and plasmids are often tens of kilobases long, yet the region that carries your biological story may occupy only a single locus. Showing the entire molecule squeezes that locus into a tiny sliver of the circle, while physically slicing the sequence down to `1..360` destroys its true reference coordinates so readers can no longer match ticks back to GenBank, GFF3, or BLAST records.

`ggchord` solves this with **display windows** inside `layout_sequences(windows = ...)`. A window tells the coordinate system which portion of a complete reference to show without renumbering a single base. Whenever a window omits part of the full molecule, mark that genuine discontinuity explicitly with **`geom_seq_break()`**.

## Crop a focus window while preserving original coordinates {#window-crop}

A window table requires four columns: **`instance_id`** (a unique label for each displayed copy), **`seq_id`** (the registered complete reference), and ascending **`start`** / **`end`** coordinates within `1..L`.

Below, the **left** panel shows the complete references **A** (`1000 bp`) and **B** (`800 bp`). The **right** panel crops **A** down to bases `120–480` while keeping **B** full length (`1–800`), and adds `geom_seq_break(shape = "double_slash")` to signal the omitted flanking DNA:

{{example:chord-window-crop}}

Inspect the **right** panel carefully:

1. **Original coordinate numbers are preserved:** Sequence **A** starts at `120` and ends at `480`—it never resets to `1..361`. The ribbon connecting `A 180–340` to `B 220–380` still sits on the exact recorded coordinates.
2. **Focus zooms the visual budget cleanly:** Because the omitted `1..119` and `481..1000` segments no longer occupy arc space, the `161 bp` match expands dramatically across A's arc, making fine-grained annotation far easier to read.
3. **Never place a break on an uncropped sequence:** `geom_seq_break()` automatically locates real truncation boundaries produced by `windows`. Adding a break mark onto a complete `1..L` sequence without a display window would imply missing sequence where none exists—always reserve breaks strictly for genuine displayed discontinuities.

## Choose break mark styles for truncated boundaries {#breaks}

`geom_seq_break()` supports three crisp visual symbols controlled by **`shape`**, with physical size in millimetres set by **`size`** (which accepts a single value, a vector, or values named by reference or `instance_id`):

- **`"slash"`**: a subtle single diagonal cut line, compact on dense multi-window rings.
- **`"double_slash"`**: classic double diagonal break marks (`//`), immediately recognizable in molecular biology figures.
- **`"zigzag"`**: a bold sawtooth discontinuity that stands out strongly on wide `"band"` backbones or publication overviews.

Compare all three shapes on the exact same split reference (**A** shown in two windows: `1–320` and `600–1000`, omitting `321–599`):

{{example:chord-break-shapes}}

Notice how the break symbols automatically appear strictly at the omitted internal junction (`320` and `600`) and stay absent from the true outer ends (`1` and `1000`) and from the uncropped sequence **B**. Because `size` is measured in physical millimetres, `3.2–3.6 mm` reads clearly on a standard `160 mm` canvas without swallowing adjacent ticks.

## Display the same reference twice with `instance_id` {#instances}

Because every row of `windows` carries its own **`instance_id`**, you can display the *same* reference sequence more than once around a single circle—without duplicating the source sequence in your reference table or pretending two genomes exist.

When a reference appears twice (here `A_copy1` and `A_copy2` both project sequence **A**), links and labels must specify **`instance_id`** (and **`instance_id2`** on links) so `ggchord` knows unambiguously which copy owns each endpoint:

{{example:chord-repeated-instances}}

Follow both coloured ribbons in the figure:

- The ribbon from `A_copy1` (`A 15–35`) anchors cleanly to the first displayed copy of A and terminates on `B_mid` (`B 10–30`).
- The ribbon from `A_copy2` (`A 60–80`) anchors to the second displayed copy of A and terminates on `B_mid` (`B 45–65`).

If you omit `instance_id` on a link attached to a duplicated reference, `ggchord` refuses to guess which copy to draw and reports the exact ambiguous endpoint columns (`instance_id` and `instance_id2`). Similarly, when passing a custom data frame to `geom_seq_label()` for duplicated instances, map `aes(seq_id = seq_id, instance_id = instance_id, label = ...)` so each copy displays its own label.

## Focus real phage genomes on a homologous locus {#real-window}

Now apply display windows to two real bacteriophages from `genome_comparison_example`: **MT108731.1** (`64,323 bp`) and **MT118296.1** (`32,090 bp`). We register their true complete lengths in `seqs`, define windows spanning `20,000–55,000 bp` on `MT108731.1` and `1,000–32,090 bp` on `MT118296.1`, filter the high-identity HSPs (`>= 85%`) whose endpoints lie fully within those windows, and draw the focused chord plot with `geom_seq_break(shape = "double_slash")`:

{{example:chord-real-locus-window}}

Notice how cleanly every rule from earlier in this lesson scales to real genomic data: `MT118296.1`'s full length (`32,090`) is honoured strictly (any window end past `32,090` triggers an immediate out-of-bounds error), every surviving ribbon preserves its original BLAST coordinates and percent identity fill, and the double-slash markers explicitly remind readers which ends were cropped from the complete genome.

## Filtering links and features consistently with windows {#window-filtering}

When you display only a sub-window of a genome, any alignment or feature whose coordinates fall outside that window will be clipped or excluded from view. Keeping your downstream layers consistent with `windows` avoids two common surprises:

1. **Always check exact molecule lengths first:** If your window table sets `end = 36000` for a sequence whose registered `length` is `32090`, `ggchord` stops immediately with `Layout windows must lie within a known complete reference`. Inspect `seqs$length` whenever building programmatic windows.
2. **Decide how to handle partially overlapping hits:** In the real phage example above, we kept only alignments lying *completely* inside both windows so every ribbon end visibly anchors within the plotted arc. For broader gene annotations or tracks that cross a window edge, `focus_ggchord_data(x, loci, boundary = "trim")` trims intervals cleanly at the window boundary while preserving source provenance and original coordinate lineage.
3. **Name `instance_id` descriptively:** When a plot includes several cropped windows from one chromosome (for instance `chr1_proximal` and `chr1_distal`), descriptive `instance_id` values make downstream debugging, label targeting (`geom_seq_label(data = ...)`), and `map_ggchord_position(..., instance = ...)` queries effortless to read.

| Scenario | Recommended `windows` setup | Break mark rule |
| --- | --- | --- |
| Zoom one homologous region on a long genome | One row per displayed sequence with `start > 1` or `end < length` | Add `geom_seq_break()`—marks appear only at cropped ends |
| Omit an uninformative central region on one genome | Two rows sharing the same `seq_id` with distinct `instance_id` values | Break marks appear automatically at the internal gap junction |
| Show the same complete genome twice for comparison | Two rows with `start = 1, end = length` and distinct `instance_id` values | No break marks needed (both copies show complete `1..L`) |
| Compare full genomes with clade gaps | Do **not** use `windows`; use `seq_groups()` + `group_gap` | Never place breaks on complete, uncropped sequences |

## Separating source coordinates, window spans, and orientation {#coordinate-layers}

When you build complex multi-window rings—such as inspecting two separated islands of one bacterial chromosome alongside a complete phage—it helps to think of `ggchord` as tracking **three distinct coordinate tiers**:

1. **Source reference (`1..L`):** Registered once inside `ggchord(seqs, ...)`. Original BLAST, GFF3, and depth tables stay untouched in this exact coordinate system; cropping a plot never rewrites your biological input files.
2. **Displayed window (`windows` row):** Selects a closed interval `[start, end]` inside `1..L`, assigns a unique **`instance_id`**, and optionally sets its own display **`orientation`** (`1` forward, `-1` reversed). A single sequence can contribute forward and reverse-complemented windows simultaneously without altering the source record.
3. **Projected angle on the ring:** Computed automatically from the total displayed span of all visible windows (or equalised if you choose `length_mode = "equal"`). When a figure needs to map an angle back to an exact genomic position for QA or custom annotations, pass `instance = "A_copy1"` into `map_ggchord_position()` or inspect the resolved window table via `inspect_ggchord()`.

Keeping those three tiers strictly separate is why your `geom_seq_break()` markers, tick rulers, gene arrows, and ribbons always agree on the exact same base coordinate—even after rearranging window order, flipping a single island, or zooming into a 300 bp hotspot inside a 64 kb genome.

## Common window and instance errors {#window-errors}

- **Ambiguous link endpoints on duplicated references:** Whenever the same `seq_id` appears in two or more `windows` rows, every link, gene, or track record touching that sequence must include `instance_id` (and `instance_id2` on links). Omitting it produces an explicit ambiguity error rather than picking the first copy silently.
- **Overlapping `orientation` arguments:** Each row of `windows` can also carry its own optional `orientation` column (`1` or `-1`) if you want one displayed copy forward and another reversed on the same ring. Keep `instance_id` unique across the entire plot so every layer resolves unambiguously.
- **Forgetting `source` coordinates on ticks:** By default, `scale_seq_continuous()` shows true reference coordinates on cropped windows so tick labels remain traceable to the original file; if you ever need relative `1..W` distance across a cropped locus, switch explicitly with `coordinates = "local"` and state that change clearly in the caption.
- **Double-counting statistics across repeated instances:** Showing `A_copy1` and `A_copy2` helps visual comparison, but never treat two display windows as two independent genomes when reporting match counts or GC summaries in your paper—always compute summaries against the unique source records in `seqs`.
