Once you have more than two genomes around a circle, the default placement—starting at 12 o'clock, running counterclockwise, evenly spaced, proportional to length—rarely gives the cleanest picture on the first try. Links cross unnecessarily, a dense cluster on one side needs breathing room, or a short plasmid shrinks to a sliver beside a much larger chromosome.

`ggchord` separates these concerns cleanly: **`coord_chord()`** controls the global polar frame (`start_angle` and `direction`), while **`layout_sequences()`** controls sequence `order`, display `orientation`, angular `gap`, and `length_mode`. None of these controls modify your source data tables or renumber any residue coordinate.

## Rotate the starting angle and flip circle direction {#angles}

By default, `coord_chord()` places the start of the first sequence at `start_angle = 0` (12 o'clock) and steps around the circle with `direction = "counterclockwise"`. Remember that `start_angle` is measured in degrees counterclockwise from 12 o'clock across all polar coordinates in `ggchord` (`coord_chord()`, `coord_circular()`, and `coord_spokes()`), so `start_angle = 90` rotates the opening to 9 o'clock, and `start_angle = -40` shifts it clockwise past 1 o'clock.

Compare the exact same three-sequence plot in the default frame (left) versus rotated 90° and running clockwise (right):

{{example:chord-start-direction}}

Look closely at where sequence **A** starts and which way **A → B → C** progresses in both panels:

- In the **left** panel (`start_angle = 0, direction = "counterclockwise"`), A begins at 12 o'clock and sweeps counterclockwise toward 9 o'clock, followed by B and C.
- In the **right** panel (`start_angle = 90, direction = "clockwise"`), A begins at 9 o'clock and sweeps clockwise over the top toward 12 o'clock. Every arrow on A, B, and C reverses its sweep around the circle together with the sequence order.

Rotating the circle is purely a framing choice: use it to move an important focal genome to the top or bottom of a figure, or to keep wide crossing ribbons horizontally balanced rather than bunched along one side. Notice that in this example the link still connects `A 15–40` to `B 20–45`—not a single source coordinate changed.

## Reorder sequences and reverse orientations to untangle crossings {#order-flip}

In real comparative genomics, crossing ribbons often stem from two completely harmless display choices: two closely related genomes sit on opposite sides of the circle, or one sequence happens to be stored in the reverse-complement orientation relative to its neighbour.

`layout_sequences()` resolves both issues without touching your input tables:

- **`order`** sets the exact sequence order around the ring (a complete character vector matching every registered `seq_id`).
- **`orientation`** flips individual sequences using `1` (forward) or `-1` (reversed), best passed as a named vector such as `c(A = 1, B = -1, C = 1)` so reordering `order` never silently applies `-1` to the wrong genome.

Below, the **left** panel shows sequences **A**, **B**, and **C** in their raw order with both matches crossing awkwardly across the middle. The **right** panel puts **C** next to **A** and reverses **B** (`B = -1`):

{{example:chord-order-flip}}

Inspect the **right** panel carefully:

1. **Both ribbons open cleanly without twisting or crossing.** Because B's ruler now runs in reverse (`80` down to `1`), B's terminal arrowhead points opposite to its original sweep, and interval `B 55–75` lands right beside `A 15–35`.
2. **Source coordinates remain intact:** Notice the ticks on B still read `55` and `75`—`orientation = -1` never re-indexes a sequence from `L - pos + 1`. Readers can still look up `B 55–75` directly in the original FASTA or BLAST file.
3. **Prefer named vectors for `orientation`:** Writing `orientation = c(1, -1, 1)` applies positionally to the *displayed* order, so later reordering `A, B, C` into `A, C, B` would accidentally flip C instead of B. Always key `orientation` by `seq_id`.

## Set uniform or per-sequence angular gaps {#gaps}

Between adjacent arcs on a chord diagram, **`layout_sequences(gap = ...)`** inserts angular clearance measured in **degrees** (out of the full 360° circle). A single number such as `gap = 12` places identical spacing after every sequence.

When one boundary needs extra breathing room—for example, to separate an outgroup, make room for a dense cluster of exterior labels, or accommodate a tall axis title—pass a named numeric vector keyed by `seq_id`. Each value specifies the angular gap *immediately after* that sequence:

{{example:chord-named-gaps}}

Check the three gaps directly around the circle:

- After **A**, the gap is a tight `6°`, keeping A and B close together across their matching ribbon.
- After **B**, the gap widens dramatically to `28°`, visibly separating the A–B pair from C.
- After **C** (returning to A), the gap is an intermediate `12°`.

Because every degree spent on `gap` is subtracted from the circle circumference available to the sequence arcs, keep total gaps moderate (typically `4°`–`15°` per sequence on a 4–8 genome plot). If you set excessive gaps whose sum approaches or exceeds `360°`, no angular budget remains for the sequences and `ggchord` stops with an explicit error rather than collapsing arcs to zero width.

## Compare true length proportions against equal arcs {#length-mode}

Sometimes a plasmid or viral fragment is much smaller than a bacterial chromosome or long reference genome (`50 bp` versus `200 bp` in the teaching example below). Under the default `length_mode = "proportional"`, the `50 bp` arc is one-quarter the length of the `200 bp` arc—honest to physical DNA length, yet potentially tight if you want to annotate many features on the shorter molecule.

Switching to `layout_sequences(length_mode = "equal")` gives every displayed sequence the same angular arc length around the circle while keeping each sequence's true `1..L` tick scale intact:

{{example:chord-length-mode}}

Read both panels side by side before ever choosing `equal` in a publication figure:

- In the **left** panel (`proportional`), the exact same `25 bp` match (`Long 20–44` ↔ `Short 10–34`) occupies the **exact same physical arc length** on both references. Readers can judge absolute base-pair equality visually at a glance.
- In the **right** panel (`equal`), `Long` (`200 bp`) and `Short` (`50 bp`) span identical angular wedges. As a result, the `25 bp` match occupies half of `Short`'s arc (`25 / 50`) but only one-eighth of `Long`'s arc (`25 / 200`). Equal mode is ideal when comparing **relative fractional occupancy** or reading dense gene maps on short molecules, provided your figure caption explicitly states that arcs are scaled to equal display length and readers must consult the tick labels for absolute sizes.

## Combine layout controls cleanly with `fit` and `clip` {#frame}

As you rotate, reorder, widen gaps, and add exterior labels, `coord_chord()` offers two framing controls to keep nothing cut off at the panel border:

- **`fit = "geometry"`** (default) computes panel limits tightly around sequence backbones, ribbons, and tracks.
- **`fit = "labels"`** expands panel limits automatically after measuring text widths on the active graphics device so sequence and annotation labels remain fully visible inside the canvas.
- **`clip = "off"`** disables hard panel clipping so long leader lines or exterior annotations never lose their last few letters during layout adjustment.

Pair `layout_sequences()` with `coord_chord(fit = "labels", clip = "off")` whenever preparing final multi-genome figures—every plot from here forward relies on this clean separation between *data order* (untouched), *display layout* (`layout_sequences()`), and *polar frame* (`coord_chord()`).

## Choosing `start_angle`, `order`, `orientation`, and `gap` in practice {#recipe-tips}

When preparing a publication chord figure from scratch, work through these four layout decisions in exact order—doing them out of order wastes time tweaking angles on a ring whose crossings have not yet been resolved:

1. **Resolve `order` and `orientation` first:** Place the pair of genomes sharing the largest aligned blocks next to each other, and flip any genome whose majority alignment support runs on the reverse strand (`-1`). This removes the largest central crossings before any cosmetic adjustment.
2. **Choose `length_mode` based on your scientific claim:** Use `"proportional"` whenever molecule sizes are comparable (within roughly `5×` of one another) or when genome size difference itself is part of the result. Switch to `"equal"` only when a tiny plasmid or locus must sit beside a huge chromosome and you need readable tick marks on both.
3. **Set `gap` values to match your annotation load:** An unlabelled overview looks crisp with `4°–8°` gaps; a four-genome plot carrying radial ticks, exterior CDS callouts, and an outer coverage ring benefits from `12°–22°` gaps so neighbouring end labels never collide across arc junctions.
4. **Rotate `start_angle` last:** Once crossings are untangled and gaps feel balanced, adjust `start_angle` to place the focal reference at 12 o'clock (or symmetrically across the top arch) and align the vertical midline cleanly with your manuscript column.

| Control | Function | Unit / Domain | Effect on source coordinates |
| --- | --- | --- | --- |
| `start_angle` | `coord_chord()` | Degrees CCW from 12 o'clock | None (display rotation only) |
| `direction` | `coord_chord()` | `"counterclockwise"` / `"clockwise"` | None (display sweep only) |
| `order` | `layout_sequences()` | Complete character vector of `seq_id` | None (display order only) |
| `orientation` | `layout_sequences()` | `1` / `-1` (named by `seq_id` preferred) | None (ticks still show `1..L`) |
| `gap` | `layout_sequences()` | Degrees (scalar or named by `seq_id`) | None (sum must stay `< 360°`) |
| `length_mode` | `layout_sequences()` | `"proportional"` / `"equal"` | None (display scaling only) |
| `fit`, `clip` | `coord_chord()` | `"geometry"` / `"labels"`, `"on"` / `"off"` | None (panel framing only) |
