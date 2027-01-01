Dense plasmid maps frequently have plenty of curved room for feature arrows yet far too little horizontal margin to print every single label simultaneously. Rather than deleting biological features or shrinking text to microscopic specks, keep **all physical feature bodies** in the plot and apply `ggchord`'s **circular label curation**, **preset regions**, **repeat grouping**, and **measured layout diagnostics** systematically.

## Label a curated subset without dropping features {#geometry}

Below, three overlapping intervals sit near bases `24–32`. Drawing **all three** feature bars in `geom_feature(id = "features")` preserves complete lane geometry honestly, while passing only the first and third rows (matched by stable **`feature_id`**) into `geom_feature_label(layer = "features")` keeps text sparse and readable:

{{step:feature-subset-labels:names}}

Run the full snippet and trace each crisp leader line straight back to its own concentric lane:

{{example:feature-subset-labels}}

Notice how cleanly that principle scales onto real vectors like `pUC19` or `pETDuet-1`: hiding redundant `"hypothetical"` text never deletes a single physical arrow from the plasmid!

## Group nearby duplicate annotations with `repeats = "collect"` {#repeats}

When two or more nearby features share identical text (for example, twin `EcoRI` sites at `120–140` and `145–165 bp` on `pRep`), pass **`repeats = "collect"`** inside `geom_feature_label()`:

{{example:circular-repeats-collect}}

Keep one realistic expectation in mind (verified directly from the rendered PNG above): **`repeats = "collect"` collapses duplicate labels under a shared bracket when callouts actually compete for space.** On a spacious `1,000 bp` ring where both `EcoRI` labels easily fit horizontally with clean gap between them, `ggchord` preserves individual pointers directly to each bar; on crowded real vectors packed with `40+` features, `repeats = "collect"` merges neighbouring identical callouts automatically to save precious perimeter margin!

## Three flagship controls for real high-density plasmids {#full}

When upgrading from teaching rings to real 13-vector publication maps such as [pUC19](case-circular.md) or [pETDuet-1](plasmid-duet.md), three controls carry most of the heavy lifting:

1. **`layout_annotations(preset = "circular_inside")`:** Activates coordinated interior-plus-exterior label presets tuned specifically for circular plasmid geometry.
2. **`geom_feature_label(..., repeats = "collect")`:** Consolidates crowded identical annotations under shared brackets with exact counts instead of printing colliding duplicates.
3. **`label_layout_repel(region = "on_feature", fallback = c("inside", "outside"))`:** Attempts placing short names *directly on top* of their feature bar first, falling back cleanly to an interior callout or an exterior dashed leader only when the curved bar is too narrow to hold text!

## Audit crowded rings programmatically at exact export dimensions {#size}

Never trust an RStudio preview screenshot alone before sending a plasmid map to a journal. Call **`measure_ggchord_layout()`**, **`diagnose_ggchord()`**, and **`map_ggchord_position()`** at your exact target submission width and height (`160 × 160 mm` PDF):

{{example:circular-diagnose-query}}

Read the exact printed output verified above: **`issues = 0`**, and querying `source_position = c(1, 250, 500, 750)` returns the exact four compass corners on the measured PDF canvas—`1` near 12 o'clock (`x = 0.509, y = 0.967`), `250` near 3 o'clock (`x = 0.862, y = 0.553`), `500` near 6 o'clock (`x = 0.509, y = 0.137`), and `750` near 9 o'clock (`x = 0.153, y = 0.551`)—each stamped **`status = "available"`**!

## Troubleshooting crowded circular labels {#density-troubleshoot}

- **`diagnose_ggchord()` flags unplaced or overflowing labels:** Lower `coord_circular(radius = ...)` slightly (e.g., from `0.86` to `0.78`), enable `fallback = c("inside", "outside")`, or export at slightly wider physical dimensions (`width = 10, height = 8, units = "in"`).
- **Subset label jumps onto the wrong feature bar:** Confirm both `geom_feature()` and `geom_feature_label()` map **`feature_id`** inside `aes()` and share matching `id = "features"` / `layer = "features"`.
- **Two short adjacent names touch along the outer top arc:** Increase `padding` inside `label_layout_repel()` or filter non-essential regulatory marks out of the label table while keeping their bars drawn.
- **Automated script checking `status == "ok"` fails:** Check for **`status == "available"`**, the exact status string returned by `map_ggchord_position()`.

## Reading `layout_annotations(preset = "circular_inside")` options clearly {#layout-presets}

When annotating a high-density vector such as **`pETDuet-1`** or **`pcDNA3.1(+)`** carrying `20–40` features, calling **`layout_annotations(preset = "circular_inside")`** coordinates interior ring clearance (`center_radius`, `center_padding = 2 mm`), lane-to-label band spacing (`band_gap = 1 mm`), and explicit failure handling (`on_failure = "error"` vs. `"warn"`). Setting **`on_failure = "error"`** (the safe default) guarantees no important resistance marker or promoter ever disappears silently from a publication map just because one label overlapped!

## Curating dense label tables cleanly with `dplyr` {#curate-labels}

Before reaching for extreme font shrinkage, build a clean curated label table in `dplyr`:

- **Keep physical geometry complete:** Always pass the **full `features` table** to `geom_feature(id = "features")` so concentric lanes, CDSs, and short regulatory boxes represent the true plasmid faithfully.
- **Filter redundant text only:** Pass a curated subset to `geom_feature_label(layer = "features")`—for example, hiding minor `primer_bind` entries, duplicate `RBS` marks, or `"hypothetical"` ORFs—and wrap verbose names (`"CMV immediate-early enhancer"` → `"CMV enh."`) using `dplyr::case_when()` (the exact editorial technique used inside `case-circular-rings.R`!).
- **Keep comfortable font size (`3.0–3.5`):** Crisp short labels read effortlessly across thumbnails, printed PDFs, and wide slides alike!

## Why measuring `diagnose_ggchord()` matches your target PDF down to millimetres {#measure-device}

Graphics devices measure text glyph widths slightly differently (`png()` vs. `pdf()` vs. `svglite()`). Always pass the **exact target submission format and size** into `measure_ggchord_layout(p, width = 160, height = 160, units = "mm", device = "pdf")`. When `diagnose_ggchord(m)$issues` returns `0` rows at that exact PDF size, you gain deterministic proof that zero labels clip, overlap, or fall off the plasmid ring when uploaded to the journal portal!

## Handling dense multiple cloning site (MCS) clusters gracefully {#mcs-density}

Even on otherwise uncluttered plasmids like `pUC19`, **`10` restriction sites routinely crowd inside one `60 bp` MCS arc!** The cleanest solution is **splitting annotation families radially**: keep `geom_primer_label()` outside (`region = "outside"`), keep `geom_cuts_label()` inside (`region = "inside"`), and display strictly **unique single-cutters** (`add_count(enzyme) |> filter(n == 1)`) unless a reader specifically asks for all-site diagnostic cuts.

## Deciding among `"on_feature"`, `"inside"`, and `"outside"` label regions {#region-choice}

Each plasmid annotation calls for the label region matching its length and surrounding density:

| Feature class | Best `label_layout_repel(region = ...)` | `fallback` order |
| --- | --- | --- |
| Long CDS (`> 600 bp` on a `3–5 kb` plasmid) | `"on_feature"` | `c("inside", "outside")` |
| Medium promoter or origin (`150–500 bp`) | `"inside"` | `c("outside")` |
| Short unique enzyme cut or PCR primer | `"outside"` (primers) / `"inside"` (cuts) | Keep families split! |
| Dense cluster of `5+` features inside a `200 bp` arc | `"outside"` with `fit = "wrap"` | Raise `offset` slightly (`5–8 mm`) |

Notice how combining **`region = "on_feature"` with `fallback = c("inside", "outside")`** maximizes visual economy: broad genes like `AmpR` or `lacZ` carry crisp centred names straight inside their own curved arrows, freeing precious outer elbow slots strictly for tiny promoters and restriction enzymes!

## Controlling `on_failure = "warn"` versus `"error"` during iteration {#on-failure}

During early **exploratory layout drafts**, temporarily switching `layout_annotations(on_failure = "warn")` lets the plot finish rendering so you can inspect *all* remaining problem spots in one visual glance instead of fixing them one error at a time. **Always restore `on_failure = "error"` before final publication export** so your script asserts zero unplaced annotations deterministically!

## Interpreting `map_ggchord_position()` coordinates on circular rings {#circular-map-check}

Notice in `circular-diagnose-query` that `pDiag 1`, `250`, `500`, and `750` form a symmetric cross centered near `(x = 0.509, y = 0.552)` with radius `~0.41` in normalized PDF display coordinates. That deterministic coordinate query enables automated figure tests, interactive SVG tooltips, and exact callout anchoring directly on top of finished circular vectors without ever guessing screen pixel positions!

## Tuning `center_radius`, `center_padding`, and `band_gap` inside `layout_annotations()` {#annotation-radii}

On high-density plasmids carrying dozens of labels inside the ring, `layout_annotations()` coordinates the inner label solver using three concrete geometric controls: `center_radius` reserves a clear circular hub for the plasmid title and length, `center_padding` adds a safety ring around that hub so curved leader lines never graze letters, and `band_gap` separates concentric annotation bands cleanly. Increasing `band_gap` by even `0.5 mm` breaks up dense radial ladders into readable tiers, while lowering `center_radius` slightly recovers room for extra interior callouts when the plasmid name is short.

## Auditing every `diagnose_ggchord()` issue at your real `width`, `height`, and `units` {#diagnose-exact-size}

Calling `diagnose_ggchord(plot, width = ..., height = ..., units = "in", action = "report")` runs the full physical layout solver at the exact device size your publisher requested without guessing from a screen window. Because text glyph metrics stay fixed in points while the ring shrinks or grows with canvas size, a layout reporting zero issues at `8 × 8 in` can suddenly report crowded or dropped labels at `4 × 4 in`. Always run `diagnose_ggchord()` right beside your final `ggsave()` dimensions, inspect the returned issue count and status rows, and resolve crowded tiers by curating labels or tuning `preset` rather than hiding warnings.

## Distinguishing `action = "report"` from stricter checks inside automated pipelines {#diagnose-action}

During exploratory design, `action = "report"` lets you inspect crowding diagnostics interactively and compare two label presets side by side without halting your script. Once a figure is locked for manuscript regeneration, pairing strict diagnostics with `on_failure = "error"` inside `layout_annotations()` ensures an unexpected upstream annotation update—such as ten newly predicted ORFs added to a GenBank file—never sneaks clipped or overlapping labels past your build script unnoticed.

## Verifying `map_ggchord_position()` round-trips across the plasmid origin {#map-origin-roundtrip}

Before trusting a programmatic annotation table or an external highlight overlay, pass four compass coordinates—base `1`, roughly `L/4`, `L/2`, and `3L/4`—into `map_ggchord_position(plot, data, from = "source", to = "display")`. Confirm that every row returns `status = "available"` and that the angular progression matches your intended `start_angle` and `direction`. That lightweight sanity check catches rotated sequences, accidental duplicate IDs, and flipped coordinate assumptions in less than a second.

## Why hiding redundant duplicate labels beats shrinking font size below `6 pt` {#hide-vs-shrink}

When faced with twenty identical repeat motifs or six copies of a linker tag on a dense plasmid, many users instinctively shrink label text down to `4–5 pt` just to squeeze every string onto the page. In print, text below `6 pt` becomes illegible and fails journal production checks. Using `repeats = "collect"` in `geom_feature_label()` preserves every underlying feature silhouette on the ring while collapsing redundant text pointers cleanly when crowded—preserving scientific completeness without sacrificing readability.
