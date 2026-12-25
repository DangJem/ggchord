In a chord diagram, ribbons do far more than show *that* two sequences share similarity—they convey relative orientation, block boundaries, routing clarity, flow direction, and quantitative divergence. Choosing the right ribbon geometry and line-link layer turns a tangled bundle of overlapping bands into a clear visual argument.

This lesson covers every major connection control available in `coord_chord()`: distinguishing parallel hits from reverse-strand inversions, switching between `"curve"`, `"straight"`, and `"shared"` routes, clearing crowded interior crossings with `avoid = "smooth"` and `position_offset_ends()`, rendering endpoint colour gradients (`fill_mode = "endpoint"`) and directional tips, and drawing point-to-point links with **`geom_link_line()`**.

## Distinguish parallel matches from reverse-strand inversions {#inversion}

In `ggchord`, interval coordinates are always ascending (`start <= end` and `start2 <= end2`). Whether a match aligns in the same orientation or on opposite strands is recorded explicitly in **`strand`** and **`strand2`**.

Compare two otherwise identical matches between **A** (`20–45 bp`) and **B** (`25–50 bp`):

{{example:chord-ribbon-inversion}}

Trace both edges of each ribbon carefully:

- **Left panel (`strand = "+", strand2 = "+"`):** The lower edge of A connects to the corresponding lower edge of B, producing a smooth, untwisted band representing a forward/parallel alignment.
- **Right panel (`strand = "+", strand2 = "-"`):** Because the second interval lies on the minus strand, A's start (`20`) pairs with B's end (`50`) while A's end (`45`) pairs with B's start (`25`). The ribbon twists neatly across its waist, revealing the biological inversion immediately without ever writing `start2 > end2`.

Remember a vital distinction when reading complex multi-genome rings: a **single twisted ribbon** signals a reverse-strand inversion in the alignment record itself, whereas **two flat ribbons crossing each other** reveal a change in relative order along the circle.

## Choose between `"curve"`, `"straight"`, and `"shared"` routes {#routes}

`geom_link_ribbon()` accepts a **`route`** argument (always pass its full name `route = ...`, because it sits after `...` in the signature to avoid partial-match collisions):

- **`route = "curve"`** (default): smooth quadratic Bezier ribbons pulled gently toward the circle center, producing the classic organic Circos silhouette.
- **`route = "straight"`**: crisp straight-sided polygons joining the exact interval edges directly across the interior—helpful when you want clean geometric precision or minimal interior bowing.
- **`route = "shared"`**: routes ribbons through a slightly tighter shared interior corridor so multiple links across wide rings flow more harmoniously.

Compare all three routing modes on the same three-sequence example:

{{example:chord-ribbon-routes}}

Notice that every route keeps the exact same anchor coordinates on **A**, **B**, and **C**. Route only changes how the interior path travels between those fixed endpoints.

## Clear backbones with `avoid`, `gap`, and `position_offset_ends()` {#avoid}

When ribbons pass close to intermediate backbones or sit flush against thin line rulers, edges can visually swallow the sequence ticks or arrow strokes. Three complementary controls restore clean separation:

- **`gap`**: nonnegative physical clearance in millimetres between each ribbon front and the backbone or avoided obstacle (accepts a scalar or per-sequence named vector).
- **`avoid = "smooth"`**: smoothly nudges ribbon paths around intervening obstacles (tune firmness with `avoid_strength`).
- **`position_offset_ends(offset, offset2)`**: shifts both ribbon ends radially along the backbone normal in signed physical millimetres—**negative** values pull ends cleanly inward away from sequence arrows and outer ticks, while positive values push ends outward.

Compare the tight, zero-gap ribbons on the **left** with smooth avoidance and `-4 mm` inset ends on the **right**:

{{example:chord-ribbon-avoid}}

The `-4 mm` inward radial gap in the **right** panel instantly stops the filled ribbons from bleeding into the coloured sequence arrows—an easy polish used in multi-genome chord plots.

## Render endpoint colour gradients and directional tips {#gradient-tips}

Standard ribbons use `fill_mode = "solid"` with a single `fill` aesthetic (such as `identity_pct`). When your story emphasizes *from which source to which target* a relationship runs—such as horizontal gene transfer, duplication flow, or syntenic lineage—switch to **`fill_mode = "endpoint"`** and supply **`fill_from`** and **`fill_to`**. Pair it with **`tip = "to"`** (or `"from"` / `"both"`) and **`tip_length`** (in millimetres) to add crisp directional arrowheads:

{{example:chord-ribbon-gradient-tips}}

Look closely at the contract difference: `fill_mode = "endpoint"` **must** use `fill_from` and `fill_to` (either fixed colours as shown here, or explicit scales for those two aesthetics), never `fill`. Trying to mix `fill` with `fill_mode = "endpoint"` triggers an immediate error so you never accidentally mask one endpoint colour.

## Draw point-to-point matches with `geom_link_line()` {#point-links}

Not every comparative observation spans an interval. When your data records single paired positions—such as orthologous anchor SNPs, conserved catalytic residues, or motif coordinates—use **`geom_link_line()`** with **`pos`** and **`pos2`** instead of inventing artificial `1 bp` intervals:

{{example:chord-point-links}}

`geom_link_line()` supports the same `route` choices (`"curve"`, `"straight"`, `"shared"`) and accepts standard `grid::arrow()` specifications for directed connections. Mapping `colour = pair_type` lets you distinguish multiple classes of point relationships in one clean legend while keeping the interior of the chord circle remarkably airy and legible.

## Summary of ribbon and line link controls {#link-reference}

Because `geom_link_ribbon()` places `route` and `fill_mode` after `...` (so that mapping `fill` never accidentally partial-matches `fill_mode`), always write those argument names in full:

| Argument | Applies to | Values / units | Typical use |
| --- | --- | --- | --- |
| `strand`, `strand2` (in `aes()`) | Ribbon | `"+"`, `"-"` | Preserves ascending bounds while twisting inverted alignments |
| `route` | Ribbon & Line | `"curve"`, `"straight"`, `"shared"` | Chooses smooth arc, straight polygon, or corridor bundle path |
| `fill_mode` | Ribbon | `"solid"`, `"endpoint"` | Switches single fill vs. dual `fill_from` / `fill_to` gradient |
| `fill_from`, `fill_to` | Ribbon (`"endpoint"`) | Fixed colours or explicit scales | Encodes directional source-to-target colour transitions |
| `tip`, `tip_length` | Ribbon | `"none"`, `"to"`, `"from"`, `"both"` / `mm` | Adds directional chevron tips at one or both ribbon ends |
| `avoid`, `avoid_strength` | Ribbon | `"none"`, `"smooth"` / numeric | Gently routes ribbons clear of intervening obstacles |
| `gap` | Ribbon | Nonnegative `mm` (scalar or named) | Leaves clean clearance between ribbon fronts and backbones |
| `position_offset_ends()` | Ribbon (`position`) | `offset`, `offset2` in `mm` | Insets ribbon ends radially away from ticks or thin rulers |
| `arrow` | Line | `grid::arrow(...)` | Adds crisp directional arrowheads to point-to-point links |

## Interpreting twisted, crossing, and nested ribbons on real genomes {#reading-ribbons}

Once a real BLAST table enters a chord diagram, interior bands rarely stay as simple as two textbook arcs. Reading them accurately becomes effortless when you separate **three distinct visual patterns**:

1. **A single ribbon with a central figure-eight twist:** Always indicates a reverse-strand inversion in that individual alignment record (`strand != strand2`). Even if the two genomes share the exact same clockwise layout orientation, the ribbon flips its pairing from `(start → end2, end → start2)`.
2. **Two flat ribbons crossing each other inside the circle:** Indicates a **rearrangement or order swap** along the genome—for example, a tail module appears before the capsid module in genome **A** and after it in genome **B**. Neither individual alignment is inverted; their relative positional order changed.
3. **One narrow ribbon enclosed inside a wider ribbon, or multiple parallel ribbons fanning from one locus:** Commonly marks **segmental duplications, paralogous repeats, or fragmented HSPs** separated by a small insertion or deletion. Switching `layout_sequences(order = ...)` or running `suggest_sequence_layout()` often untangles crossings between whole genomes without hiding genuine rearrangements.

## Self-links, duplicate records, and symmetric endpoints {#self-links}

`ggchord` allows a ribbon to connect two non-overlapping intervals on the **same** sequence (`seq_id == seq_id2`), such as inverted terminal repeats or tandem duplications inside a single phage genome. When drawing self-links, `route = "curve"` arcs cleanly inward through the empty circle interior, making intra-genome repeats immediately distinguishable from inter-genome homology.

Whenever you prepare BLAST or MUMmer tables yourself, watch out for **bidirectional duplicates**: some aligners output both `A → B` and `B → A` for the exact same hit. Plotting both rows doubles opacity silently and makes one region look twice as conserved as its neighbours. Filter symmetric pairs upstream (keeping `seq_id < seq_id2`, or for self-links `start < start2`) before calling `geom_link_ribbon()`.

## Layer order and visual polish checklist {#ribbon-polish}

When a chord plot holds more than ten ribbons, three quick habits keep the interior readable without deleting a single observation:

1. **Sort ribbons by length or identity before plotting:** Drawing the widest or lowest-identity ribbons *first* (underneath) and the narrowest or highest-identity ribbons *last* (on top) stops broad translucent bands from washing out sharp conserved core matches.
2. **Keep outlines subtle:** `geom_link_ribbon()` defaults to a muted `0.18 mm` `#53776A` border so adjacent ribbons remain distinct even when filled with similar colours. On very dense rings with `50+` ribbons, set `colour = NA` to eliminate visual moiré while keeping `alpha = 0.35–0.45`.
3. **Never substitute `geom_link_line()` for true intervals:** If your alignment table has `start..end` boundaries, draw `geom_link_ribbon()` so span differences remain honest. Reserve `geom_link_line()` strictly for true point pairs (`pos`, `pos2`) or explicitly document that you derived midpoints.
4. **Match `position_offset_ends()` to backbone side and ticks:** If coordinate ticks sit on `side = "negative"` (inside the circle), add `offset = -4, offset2 = -4` (or slightly larger in magnitude if tick labels are long) so filled ribbon ends stop cleanly inside the numbers rather than masking digits behind translucent colour.
