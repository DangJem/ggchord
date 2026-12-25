In real comparative genomics, the most interesting homologous island frequently occupies only `20–40 kb` inside a much larger bacterial chromosome or phage genome. Drawing the entire uncropped molecule wastes most of every radiating spoke on empty flank sequence. **`layout_sequences(windows = ...)`** lets you zoom straight into target intervals, display **repeated copies of the same source sequence** with independent orientations, and mark genuinely cropped boundaries honestly with **`geom_seq_break()`**—all while preserving authentic `1..L` source coordinates everywhere.

## Crop a focal spoke honestly and mark true breaks {#crop}

A window table requires four core columns: **`instance_id`** (unique display slot name), **`seq_id`** (original source accession), **`start`**, and **`end`** (1-based closed ascending coordinates). Here **A** spans `1,000 bp` in the source table while **B** (`800 bp`) and **C** (`900 bp`) are already close in size to the region of interest. Cropping only **A** to `120–480` gives both homology ribbons dramatically better visual resolution without losing a single base coordinate:

{{example:spokes-window-crop}}

Inspect the left (`full`) and right (`crop`) panels together to confirm three invariants:

1. **Ticks report genuine genomic positions:** On the cropped panel, **A**'s ruler spans **`120..480`**, never reset to `1..361`. Readers can trace every ribbon endpoint straight back to the uncropped source assembly.
2. **`geom_seq_break()` belongs exclusively to true crops:** Notice that `double_slash` marks appear **only** on **A**, whose displayed span (`120..480`) genuinely excludes upstream (`1..119`) and downstream (`481..1000`) bases. Full-length spokes **B** and **C** carry no break glyph—never place `geom_seq_break()` on an uncropped sequence merely as decoration.
3. **Proportional length reflects displayed window size:** Under `length_mode = "proportional"`, cropping **A** from `1,000 bp` down to `361 bp` shortens **A**'s spoke relative to full-length **B** (`800 bp`) and **C** (`900 bp`). If you want the cropped locus to stand prominently beside full-length references, either crop **B** and **C** around their homologous windows too or switch intentionally to `length_mode = "equal"` and state that rescaling in your caption.

Unlike `coord_collinear()`, which supports splitting a single horizontal row into side-by-side fragments separated by `segment_gap`, **`coord_spokes()` does not support `segment_gap`**. On a star layout, every window row in `wins` radiates as its own independent spoke around the `360°` hub.

## Display the same sequence twice with `instance_id` {#repeated}

Sometimes one genome needs to appear **twice** in a single spokes comparison—for example, placing a forward copy of **A** adjacent to **B** to inspect a direct repeat and a reversed copy of **A** on the other side of **B** to reveal an inverted copy without crossing ribbons over the center. Supplying two rows in `wins` with identical `seq_id = "A"` but distinct **`instance_id`** values (`"A_copy1"` with `orientation = 1`, `"A_copy2"` with `orientation = -1`) creates two independent display instances of the same underlying molecule:

{{example:spokes-repeated-instances}}

Trace carefully how both data binding and label geometry behave once `instance_id` enters the plot:

- **Link endpoints bind to explicit instances:** In `hits`, mapping `instance_id` and `instance_id2` inside `aes()` ensures the forward `A 15–35 ↔ B 10–30` match attaches solely to **`A_copy1`**, while `A 60–80 ↔ B 45–65` attaches solely to **`A_copy2`**. Without `instance_id`, `ggchord` refuses to guess which copy of **A** should receive a link, preventing silent duplication bugs.
- **Label layers need `data = wins` explicitly:** Because the main `ggchord(ref)` sequence table has only one row for **A** (`ref` does not contain an `instance_id` column), `geom_seq_label()` must pass `data = wins` with `inherit.aes = FALSE` so **`A_copy1`** and **`A_copy2`** label their respective spokes cleanly.
- **Reversed copies pull `anchor = "end"` toward the hub:** Look closely at **`A_copy2`** at 4 o'clock: because `orientation = -1` points its arrow inward toward the center, `anchor = "end"` (`pos = 100`) sits near the inner hub rather than the outer rim, placing the `A_copy2` label close to that inner arrowhead. Knowing this immediately explains why switching reversed-spoke labels to `anchor = "start"` (or lateral `anchor = "center", offset = ...`) creates crisp outer-rim symmetry when mixing forward and reversed copies.

Remember the golden evidence rule of `ggchord`: **display instances never inflate source counts**. Even when **A** appears as two spokes on screen, it remains one single source sequence in your underlying biological dataset.

## Crop three real bacteriophages around conserved loci {#real-window}

Next, apply window cropping to the real viral genomes from `genome_comparison_example`: **MT108731.1** (`20,000–55,000 bp`), **MT118296.1** (`1,000–32,090 bp`), and **OQ646790.1** (`5,000–42,000 bp`). Before passing `hits` into `geom_link_ribbon()`, filtering strictly to matches contained within each spoke's window interval keeps the rendered plot clean and auditable:

{{example:spokes-real-locus-window}}

Notice how cleanly `dplyr::inner_join()` plus `filter(start >= w1, end <= w2, start2 >= v1, end2 <= v2)` handles real BLAST records before rendering. Why filter strictly rather than assuming every partial hit clips cleanly? Because **explicit filtering guarantees every ribbon drawn in the figure reflects a complete, fully visible alignment inside the chosen windows**—and lets you report the exact count of displayed versus excluded hits honestly in your methods section or figure legend.

When you *do* want to inspect partial overlaps that cross a window boundary (rather than discarding them), verify whether retaining clipped segments misrepresents match length to readers. When summarizing total shared sequence across genomes, always compute statistics from the uncropped source link table, never purely from rows left after windowing.

## Comparing window mechanics across views {#window-table}

| Window feature | `coord_spokes()` | `coord_collinear()` | Notes |
| --- | :---: | :---: | --- |
| `windows` with `instance_id`, `seq_id`, `start`, `end` | Supported | Supported | Preserves true `1..L` tick coordinates |
| Per-instance `orientation` column in `windows` | Supported | Supported | Allows forward and reversed copies simultaneously |
| `geom_seq_break()` on truly cropped ends | Supported | Supported | Only mark edges where bases are actually omitted |
| `segment_gap` (multiple fragments sharing one row) | Not supported | Supported | Each window becomes its own spoke around `360°` |
| `group_by` + `group_gap` with windows | Supported | Supported | Assign clade column on `wins` or source `seq_data` |

## Practical checklist before publishing windowed spokes plots {#window-checklist}

1. **Double-check that `instance_id` values are globally unique:** Even when every sequence appears only once, giving each row in `wins` a clear `instance_id` keeps link and annotation joins unambiguous.
2. **Place `geom_seq_break()` strictly on truncated boundaries:** Verify `start > 1` or `end < length` before displaying double-slash break glyphs, so readers never mistakenly assume bases were trimmed off a complete plasmid or contig.
3. **Remember `hits` referencing a repeated `seq_id` need `instance_id` and `instance_id2`:** Ambiguous references fail loudly rather than multiplying ribbons silently across both copies.
4. **Watch label anchors on flipped copies:** Whenever any row in `wins` sets `orientation = -1`, check where `anchor = "end"` lands visually; move that label to `anchor = "start"` if you want all sequence names aligned along the outer perimeter of the star.

## Handling window boundaries, partial alignments, and downstream stats {#boundary-audit}

A frequent statistical trap in comparative genomics is accidentally computing genome-wide summary metrics—such as average nucleotide identity or total homologous length—from the **already filtered window table** instead of the original uncropped link table. Treat plotting windows strictly as a **display lens**: retain your full `read_blast()` and `read_gff3()` tables untouched inside separate R objects, derive `wins` and `hits_in_window` solely for rendering, and always cite the full-length counts whenever describing global conservation in text.

If you *need* to verify whether an edge-touching BLAST HSP starts inside a window (`start >= w1`) yet runs past the cropped outer boundary (`end > w2`), choose one transparent policy and record it directly in your script and figure caption:

- **Strict containment (recommended for overview stars):** Keep only alignments satisfying `start >= w1 & end <= w2 & start2 >= v1 & end2 <= v2`, as demonstrated in `spokes-real-locus-window`. Every painted ribbon represents one intact, untruncated alignment block whose complete length matches its visible ticks.
- **Explicit clipping (useful for zoomed operon borders):** Trim alignments explicitly to `[max(start, w1), min(end, w2)]` before plotting and add a subtle note in the caption warning readers that boundary-crossing ribbons continue outside the displayed window.

## Organizing multiple windows from one large chromosome cleanly {#multi-window-tips}

Because `coord_spokes()` does **not** merge multiple windows into a single fragmented spoke via `segment_gap`, displaying three distant loci from the same bacterial chromosome creates **three independent radiating spokes** (each carrying its own unique `instance_id` such as `"Chr_ori"`, `"Chr_island1"`, and `"Chr_island2"`). Assign a grouping column inside `wins`—say `region_class`—and pass `group_by = seq_groups(by = "region_class")` with `group_gap = 24` inside `layout_sequences()` so readers immediately see which radiating spokes come from the same chromosome versus comparison plasmids, while keeping `geom_seq_break()` visible exclusively on windows where `start > 1` or `end < length`. Remember to verify every link row references exact `instance_id` / `instance_id2` columns so homologous bridges attach only to the intended locus copy.
