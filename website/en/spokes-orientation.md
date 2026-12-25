By default, `coord_spokes()` places the first spoke straight up at `start_angle = 0` (12 o'clock) and advances **`direction = "clockwise"`** around the central hub—meaning a three-spoke star points roughly toward 12, 4, and 8 o'clock, and a four-spoke star forms a crisp cross at 12, 3, 6, and 9 o'clock. Adjusting **`start_angle`**, **`direction`**, **`order`**, **`orientation`**, and **`length_mode`** lets you place your focal lineage at an intuitive compass bearing, untangle unnecessary ribbon crossings before drawing any aesthetics, and keep short partner plasmids legible—all without altering a single source coordinate in your input tables.

## Rotate compass bearing and flip rotational direction {#angles}

`start_angle` follows the exact same compass convention unified across all three polar coordinate systems (`coord_chord()`, `coord_circular()`, and `coord_spokes()`): **degrees measured counterclockwise from 12 o'clock** (`0` = straight up, `90` = 9 o'clock, `-40` = slightly past 1 o'clock, `-45` = halfway between 1 and 2 o'clock). Compare the default `start_angle = 0` (`"clockwise"`), a quarter-turn rotation `start_angle = 90` (`"clockwise"`), and reversed progression `direction = "counterclockwise"` side by side:

{{example:spokes-start-direction}}

Trace the sequence progression **A → B → C** across all three panels to lock in the sign convention:

- **Left (`start_angle = 0`, `direction = "clockwise"`):** **A** points straight up to 12 o'clock, **B** steps clockwise to 4 o'clock, and **C** lands at 8 o'clock.
- **Middle (`start_angle = 90`, `direction = "clockwise"`):** **A** rotates `90°` counterclockwise to 9 o'clock. Because progression stays clockwise, **B** moves straight up to 12 o'clock and **C** lands at 4 o'clock.
- **Right (`start_angle = 0`, `direction = "counterclockwise"`):** **A** remains anchored at 12 o'clock, while **B** and **C** swap sides around the hub so **B** points to 8 o'clock and **C** points to 4 o'clock.

Rotating the star never changes a single biological coordinate, ribbon endpoint, or angular wedge size. Its real editorial value is balance: when one spoke holds a very long accession name, a dense outer GC% track, or several CDS callout labels, rotating `start_angle` slightly (`20°–45°`) positions wide horizontal text inside open diagonal corners instead of crashing straight into a right-hand **Identity (%)** colour bar or trimming against a tight manuscript column edge.

## Reorder spokes and reverse orientation with named vectors {#order-flip}

In real comparative genomics datasets, crossing ribbons rarely imply genuine chromosomal rearrangements on their own. More often, one viral or plasmid assembly was simply deposited on the reverse strand in GenBank, or sits directly across the hub from its closest relative. Inside **`layout_sequences()`**, **`order`** rearranges which spokes sit next to one another around the `360°` circle, and **`orientation`** reverses any individual spoke inward (`-1`) while preserving authentic `1..L` tick numbers:

{{example:spokes-order-flip}}

Inspect three concrete outcomes on the **right** panel compared against the tangled left panel:

1. **Both ribbons untangle into clean local wedges:** Flipping spoke **B** (`orientation = c(A = 1, B = -1, C = 1)`) redirects its backbone arrow inward toward the hub. Immediately, `B 55–75` rotates into the inner wedge opposite `A 15–35`, while `B 15–35` faces `C 15–35` smoothly across the neighbouring sector.
2. **Displayed ticks preserve source truth:** **B**'s linear ruler still prints `55..75`—never re-indexed to `L - pos + 1`. Readers inspecting the figure can cite exact GenBank coordinates directly back to the raw alignment or annotation file without performing mental subtraction.
3. **Always key `orientation` by `seq_id`:** Passing an unnamed vector such as `c(1, -1, 1)` binds `-1` silently to whichever sequence currently occupies slot 2. The moment you later test a new `order`, the reversal silently jumps onto a completely different genome. Keying `orientation` by exact sequence identifier (`c(A = 1, B = -1, C = 1)`) eliminates that silent bug permanently.

Keep in mind one subtle consequence for downstream label placement whenever a spoke is flipped to `-1`: **the geometric tip (`pos = L`) moves to the inner hub end of the spoke**, while `pos = 1` moves to the outer rim! If you attach `geom_seq_label(anchor = "end")` to a star containing a reversed spoke, that flipped spoke's label sits closer to the central hub—which explains why either placing reversed-spoke labels at `anchor = "start"` or offsetting them laterally (`side = "positive", offset = ...`) produces cleaner symmetry when mixing `orientation = 1` and `-1`.

## Compare proportional spoke lengths against equal-length spokes {#length-mode}

Comparative studies frequently pair a large chromosome or reference phage with a much smaller companion plasmid or defective phage. Here **Long** (`200 bp`), **Med** (`100 bp`), and **Short** (`50 bp`) differ by a fourfold span. Under proportional scaling, **Short** renders as a stubby arm barely a quarter the length of **Long**, leaving almost no room to read ticks or place CDS arrows. Switching to **`layout_sequences(length_mode = "equal")`** stretches every spoke to an identical radial length while preserving each molecule's true `1..L` tick marks:

{{example:spokes-length-mode}}

Read both panels critically before deciding which scaling belongs in a publication figure:

- **Left (`length_mode = "proportional"`):** Two identical `25 bp` alignments (`Long 20–44` ↔ `Med 10–34` and `Long 100–124` ↔ `Short 10–34`) span the **exact same radial distance** along every ruler. Visual length encodes physical base length honestly.
- **Right (`length_mode = "equal"`):** Because **Short** is stretched `4×` radially to match **Long**, its `25 bp` homology block occupies half of the entire spoke (`25 / 50`), whereas the equally long `25 bp` block on **Long** occupies only one eighth (`25 / 200`). Whenever you adopt `length_mode = "equal"`, state that rescaling explicitly in your figure legend so readers never confuse relative spoke fraction with absolute sequence length.

Notice also how `length_mode` interacts with `inner_radius`: on a `"proportional"` star where the shortest genome is only `10%` of the longest, raising `inner_radius` slightly (say `0.24`–`0.30`) keeps the short spoke visually distinguishable from the central opening instead of vanishing into the hub. For size ratios above `10×` where you want both honest scale and readable features on the small molecule, consider cropping the large genome to the homologous locus with `layout_sequences(windows = ...)` (covered in `3.4.5`) instead of stretching the small genome silently.

## Aligning spoke orientation with companion `coord_chord()` figures {#chord-comparison}

Many comparative genomics manuscripts pair a **chord ring** (showing dense all-against-all links) right next to a **spokes star** (highlighting linear tick spacing on a focal subset) using the exact same dataset. If you leave both coordinates at their defaults, readers immediately lose track of which genome lives where because **`coord_chord()` defaults to counterclockwise progression**, whereas **`coord_spokes()` defaults to clockwise progression**.

To keep genomes **A, B, C, D** locked in matching compass quadrants across both panels, pass `direction = "clockwise"` explicitly to `coord_chord()` (or `direction = "counterclockwise"` to `coord_spokes()`) alongside the exact same `start_angle`. When readers move their eyes left-to-right from the chord ring to the spokes star, every lineage stays anchored at the same clock position—turning two distinct projections into one cohesive analytical narrative.

## Four-step practical order for tuning spoke layout {#recipe-tips}

Follow this sequence whenever building a spokes figure from scratch so adjustments never fight each other:

1. **Lock `order` and `orientation` first:** Place the closest homologous pairs on neighbouring spokes so ribbons stay inside short side wedges instead of cutting across opposite spokes (`180°`). Flip reverse-strand assemblies to `-1` using named vectors—or start from `suggest_sequence_layout()` (covered in `3.4.11`).
2. **Choose `length_mode` to honour your biological claim:** Retain `"proportional"` whenever lengths are within roughly `5×` or size difference itself carries meaning; switch to `"equal"` only when a tiny replicon needs annotation space, and note the rescaling clearly in the figure caption.
3. **Tune `start_angle` and `direction` for canvas balance:** Because horizontal sequence names and axis tick labels occupy extra width at 3 and 9 o'clock, nudge `start_angle` (`15°`, `30°`, or `45°`) until every tip clears neighbouring legends, title margins, and panel borders cleanly.
4. **Leave spoke angular spacing automatic—unless grouping clades:** Never attempt to pass collinear `gap` into `layout_sequences()` on a spokes star. Spacing around `360°` is uniform by design; add extra angular room between phylogenetic clades exclusively via `group_by = seq_groups(...)` paired with `group_gap` in degrees (covered in `3.4.9`).

## Reference table of orientation and radial scaling controls {#orientation-table}

| Control | Owning function | Default / accepted values | Alters source coordinates? |
| --- | --- | --- | :---: |
| `start_angle` | `coord_spokes()` | Degrees CCW from 12 o'clock (`0`) | No (rotates entire star) |
| `direction` | `coord_spokes()` | `"clockwise"` (default) / `"counterclockwise"` | No (reverses progression) |
| `order` | `layout_sequences()` | Complete character vector of `seq_id` | No (changes neighbour wedges) |
| `orientation` | `layout_sequences()` | `1` / `-1` (strongly prefer named `seq_id` vector) | No (ticks remain `1..L`) |
| `length_mode` | `layout_sequences()` | `"proportional"` / `"equal"` | No (radial scaling only) |
| `fit`, `clip` | `coord_spokes()` | `"geometry"` / `"labels"`, `"on"` / `"off"` | No (adjusts canvas margin fitting) |

## Diagnosing unexpected flips, buried labels, and spacing errors {#orientation-troubleshoot}

- **A ribbon flips unexpectedly after tweaking `order`:** Check whether `orientation` used an unnamed numeric vector such as `c(1, -1, 1)`. Replace it with a named vector keyed by exact `seq_id` strings (`c(A = 1, B = -1, C = 1)`).
- **A flipped spoke's tip label lands inside the hub:** Because `orientation = -1` reverses the axis inward, `anchor = "end"` (`pos = L`) now points toward the center. Either use `anchor = "start"` for reversed spokes, or anchor labels radially at `anchor = "center"` with a lateral `side = "positive", offset = ...`.
- **Long horizontal names clip at the left or right edge:** Finish every spokes plot with `coord_spokes(fit = "labels", clip = "off")` so wide accession labels expand export margins automatically rather than cropping at the panel boundary.
- **Error stating that `gap` is unsupported:** `coord_spokes()` divides `360°` evenly among spokes automatically. Delete `gap` from `layout_sequences()`, and use `group_by = seq_groups(...)` with `group_gap` only when inserting wider angular wedges between distinct clades.
