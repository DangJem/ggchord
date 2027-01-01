On straight parallel rows, clean typography lets readers scan gene identities across multiple strains at a glance. `coord_collinear()` shares the exact same labelling layers and physical millimetre layout policies as `coord_chord()`—**`geom_seq_label()`**, **`geom_gene_label()`** / **`geom_feature_label()`**, **`label_layout_fixed()`**, and **`label_layout_repel()`**—while giving you horizontal row-anchor control (`"start"`, `"center"`, `"end"`).

## Anchor sequence row labels at `"start"`, `"center"`, or `"end"` {#seq-anchors}

Inside `geom_seq_label()`, **`anchor`** places each accession name cleanly at the left end (`"start"`), middle (`"center"`), or right end (`"end"`) of its displayed row:

{{example:collinear-seq-label-anchors}}

Match `hjust` and `offset_along` to the anchor edge so text steps cleanly outward rather than grazing tick marks:

- **`anchor = "start"`** with `hjust = 1.1, offset_along = -2`: aligns variable-length accession names cleanly down the left margin without touching tick `1`.
- **`anchor = "center"`** with `label_layout_fixed(side = "positive", offset = 4)`: places names centered right above each backbone—useful on short sparse panels.
- **`anchor = "end"`** with `hjust = -0.1, offset_along = 2`: keeps row labels clear of right-side arrowheads and terminal length ticks (`L`).

## Label a curated subset of genes without deleting geometry {#subset-binding}

Never filter unlabelled hypothetical proteins out of `geom_gene()` just to quiet the text layer—doing so erases genuine genomic context. Keep **all** rows inside `geom_gene(..., id = "genes")`, assign each row a unique **`feature_id`**, and pass only `key_labels` into **`geom_gene_label(..., layer = "genes")`**:

{{example:collinear-label-subset}}

Look closely at both rows: every `"hypothetical"` CDS arrow stays completely visible on its exact strand lane, while only `recA`, `parA`, and `dnaN` receive crisp callout text bound unambiguously via `feature_id`.

## Replace colliding fixed labels with `label_layout_repel(leader = "elbow")` {#repel-elbow}

When five adjacent genes pack tightly along a single operon (`10–58 bp` below), `label_layout_fixed()` stacks names right on top of one another. Switching to **`label_layout_repel()`** resolves collisions in physical millimetres using crisp right-angle elbow callouts:

- **`leader = "elbow"`** draws sharp orthogonal callout stems from each gene arrow to its box.
- **`arrangement = "local"`** anchors each label close to its own gene rather than drifting to the far end of the row.
- **`fit = "wrap"`**, **`wrap = 14`**, and **`max_lines = 2`** fold long protein descriptions into compact columns.
- **`padding = 1.6`** guarantees crisp millimetre clearance between neighbours.

{{example:collinear-label-repel-elbow}}

## Route elbow leaders cleanly across real phage backbones {#auto-linetype}

When exterior labels sit across a coloured sequence backbone or tick ruler, solid stems can blend momentarily into the line stroke. Adding **`segment_linetype = "auto"`** switches any leader segment to dashes automatically whenever it crosses its own backbone, restoring solid lines in open space.

Below, we apply `label_layout_repel(leader = "elbow")`, wrapping, and `segment_linetype = "auto"` to real coding sequences on `MT108731.1` and `MT118296.1`:

{{example:collinear-label-auto-linetype}}

## `label_layout_fixed()` vs. `label_layout_repel()` quick reference {#label-reference}

| Option | `label_layout_fixed()` | `label_layout_repel()` | Practical meaning |
| --- | --- | --- | --- |
| `offset` | Physical `mm` | Starting `mm` | Vertical clearance above or below row/lane |
| `offset_along` | Physical `mm` | — | Shifts label tangentially past row `start` or `end` |
| `side` | `"positive"`, `"negative"`, `"auto"` | `"positive"`, `"negative"`, `"auto"` | Places text above or below the horizontal ruler |
| `arrangement` | — | `"local"`, `"radial"`, `"perimeter"` | Keeps callouts anchored cleanly near parent arrows |
| `leader` | `"none"` (default), `"straight"` | `"straight"`, `"elbow"`, `"none"` | Draws connecting callout line from arrow to box |
| `segment_linetype` | Solid or custom | `"auto"`, solid, dashed | Dashes leader segments crossing their own backbone |
| `fit`, `wrap`, `max_lines` | — | `"wrap"`, char width, line cap | Wraps long product names neatly inside narrow strips |
| `padding` | — | Physical `mm` | Enforces minimum whitespace between text boxes |

## Diagnosing label binding, crowding, and export mismatches {#label-troubleshooting}

Three label issues account for nearly every surprise on multi-row collinear figures, and each has a clean diagnostic fix:

- **Duplicate or missing `feature_id`:** `geom_gene_label(..., layer = "genes")` binds every label row to exactly one solved feature arrow. Always build `feature_id` from stable genomic coordinates (`paste(seq_id, start, end, sep = "_")`) or GFF3 locus tags—never from product descriptions like `"hypothetical protein"`, which repeat constantly inside real genomes.
- **Unresolved `layer` reference:** Make sure the parent `geom_gene()` layer carries the exact matching `id = "genes"`. Duplicate or misspelled `id` values stop immediately with a clear error rather than guessing which layer owns the callouts.
- **Repelled labels look airy in RStudio but collide in the journal PDF:** Because `label_layout_repel()` measures text width and height in physical millimetres on the active graphics device, shrinking a `240 × 150 mm` preview down to a `160 × 100 mm` PDF tightens spacing dramatically. Always inspect with `view_ggchord(width = 160, height = 100, units = "mm")` and export with the exact same dimensions via `ggsave()`.
- **Long single-line descriptions shove the whole panel aside:** Set `fit = "wrap"`, `wrap = 14`–`18`, and `max_lines = 2` inside `label_layout_repel()`, or split adjacent dense gene pairs onto opposite sides (`side = "positive"` vs. `side = "negative"`).

## Balancing row labels against quantitative tracks and polarity caps {#label-coexistence}

When a single horizontal row hosts *all four* visual elements—sequence accession name (`geom_seq_label()`), terminal polarity (`5'`/`3'`), gene callouts (`geom_gene_label()`), and a quantitative track (`layout_track()`)—assign each element its own non-overlapping zone:

- Place **accession names** down the far left margin with `anchor = "start"`, `hjust = 1.15`, and `offset_along = -4` (push to `-7` when a `5'` cap is present).
- Reserve **`side = "positive"`** directly above the backbone for ticks and the quantitative track (`gap = 4.5`, `thickness = 8–10`).
- Route **repelled gene callouts** either above the track (`offset = 16`) or cleanly beneath the minus-strand lane (`side = "negative"`, `offset = 8`), ensuring every label sits over clean open whitespace.

## Four habits for crisp linear gene labels {#label-habits}

1. **Alternate `side = "positive"` and `side = "negative"` on dense rows:** Just like the four-genome collinear flagship, sending neighbouring labels above and below the row instantly doubles horizontal breathing room before repulsion even needs to move a box.
2. **Coordinate `gap` with label height:** If two stacked rows both carry repelled upper callouts (`~12–16 mm` tall) plus lower ribbons, set `layout_sequences(gap = 26)` or larger so top-row labels never poke into the row above.
3. **Never touch `annotation_seq_end_label()` positions:** When `5'`/`3'` polarity tags sit at row ends, push `geom_seq_label(anchor = "start")` slightly farther outward (`offset_along = -6`) so sequence names and `5'` labels stay cleanly separated.
4. **Inspect at final export dimensions:** Repelled boxes are measured in physical millimetres on the active device. Always check with `view_ggchord(width = ..., height = ..., units = "mm")` at your exact journal column size before running `ggsave()`.

## Comparing `arrangement` modes and text-fitting fallbacks {#label-fit-modes}

Inside `label_layout_repel()`, **`arrangement = "local"`** keeps each callout tightly anchored beside its own arrow—the clear default for horizontal synteny rows where readers expect labels to sit straight above their coding sequence rather than migrating to the far end of the genome. Pair it with **`fit = "wrap"`** (plus `wrap = 14`–`18` and `max_lines = 2`) for descriptive protein names like `"major capsid protein"` or `"tail assembly protein"`.

Notice also how font size interacts with column width: on a `180 mm` double-column journal figure, `size = 2.6–3.0` (`~7.5–8.5 pt`) prints crisply and leaves room for `8–12` named CDS per genome without forcing awkward leader zigzags. Whenever a locus carries `20+` genes, resist shrinking fonts below `2.2` (`~6 pt`)—instead, label only the biologically diagnostic genes via a curated subset table in `geom_gene_label(data = key_genes, layer = "genes")`, or move the complete annotation table into a concise supplementary legend.

### Handling duplicate genes across repeated windows

Whenever a single reference appears twice around one linear plot (via `instance_id`), include **`instance_id`** inside both the parent `geom_gene()` layer and the child `geom_gene_label()` layer alongside `feature_id`. That composite key guarantees each displayed copy receives its own exact anchor without cross-linking labels from `A_copy1` onto `A_copy2`.

### Coordinating label typography with `theme_ggchord_publication()`

Give sequence accession names (`geom_seq_label()`) slightly heavier emphasis (`size = 3.2–3.5`, optional `fontface = "bold"`), keep gene names crisp at regular weight (`size = 2.6–2.9`), and render leader stems in subtle neutral grey (`colour = "grey45"`). Readers immediately lock onto genome row names first, scan key functional genes second, and read exact base ticks third—creating effortless visual hierarchy even inside dense four-genome panels.

When exporting long protein descriptions containing slashes or hyphens (`"5' to 3' DNA helicase-like protein"`), inspect wrapped line breaks once at target column dimensions (`view_ggchord()`) and adjust `wrap` by `±2` characters if a single orphaned short word spills onto a third line. Keep total label count modest per row—clear, legible names for eight diagnostic genes always communicate more than twenty cramped, colliding boxes. Always preserve the full gene table on the figure even when only selected labels are displayed.
