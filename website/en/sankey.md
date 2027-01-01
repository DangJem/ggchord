Pairwise alignments are inherently **directional**: every hit connects a **query** interval (`seq_id`, `start`, `end`) to a **subject** interval (`seq_id2`, `start2`, `end2`). Unlike `coord_collinear()` (which stacks each reference once in a single vertical pile) or `coord_chord()` (which arranges each reference once around a ring), **`coord_sankey()` mirrors every registered sequence onto two parallel banks**: the **query bank** (left column by default) and the **subject bank** (right column by default). Every alignment flows cleanly left-to-right across the central corridor, making directed relationships, self-hits, and asymmetric query/subject roles readable at a single glance.

## Trace directed interval widths across mirrored banks {#draw}

Start with two short teaching sequences—**A** (`100 bp`) and **B** (`80 bp`)—mirrored onto both sides of the corridor. Two directed matches flow from **A** on the query bank (left) to **B** on the subject bank (right): a `21 bp` match (`A 20–40` → `B 30–50`) and a `6 bp` match (`A 70–75` → `B 10–15`).

{{example:first-sankey}}

Read four foundational geometric facts straight off this minimal mirrored figure:

1. **Every sequence appears twice automatically:** **A** and **B** sit vertically along the query column (left) and again along the subject column (right). Copies carrying no outgoing or incoming hits still stay visible so readers never confuse "no match" with "excluded sequence".
2. **Direction comes strictly from `seq_id` → `seq_id2`:** `coord_sankey()` never invents reverse links automatically. To display a hit flowing from **B** (query) back to **A** (subject), include an explicit row with `seq_id = "B"` and `seq_id2 = "A"`.
3. **Band width reflects true base span on each end:** Because both columns keep linear `1..L` rulers under default `length_mode = "proportional"`, the `A 20–40` edge is visibly wider than `A 70–75`, letting readers inspect expansions, deletions, or asymmetric alignment spans honestly right at the contact point.
4. **Canonical instance IDs stay consistent in every view:** Internally, `ggchord` assigns **`"left:<seq_id>"`** to every query copy and **`"right:<seq_id>"`** to every subject copy—even after you rotate the banks horizontally with `axis = "x"` (covered in `3.5.2` and `3.5.7`).

## Draw intra-genome self-links cleanly across the corridor {#self-links}

One signature advantage of mirroring sequences onto two banks is **effortless self-comparison**. In `coord_collinear()`, a paralog or tandem repeat linking sequence **A** back to **A** must loop outside the row. In `coord_sankey()`, **`sankey_self_links = TRUE`** is enabled natively: a match where `seq_id == seq_id2` simply flows horizontally across the central corridor from `"left:A"` straight to `"right:A"`—cleanly alongside cross-genome matches (`A → B`):

{{example:sankey-self-links}}

Look closely at the three colour-coded ribbons in this figure: teal (`Self (A -> A)`) joins `A 15–35` directly to `A 45–65` across the upper corridor; purple (`Self (B -> B)`) joins `B 25–48` to `B 50–72` across the lower corridor; and amber (`Cross (A -> B)`) sweeps diagonally downward between banks. Adding `tip = "to", tip_length = 2.8` marks every flow endpoint unmistakably so readers never confuse an upstream segment (`A 15–35`) with its downstream paralog (`A 45–65`).

## Scale up to three real bacteriophages {#intermediate}

Next, step up to real viral genomes from `genome_comparison_example`: **MT108731.1** (`64,323 bp`), **MT118296.1** (`32,090 bp`), and **OQ646790.1** (`57,367 bp`). Filtering CDS annotations to `>= 1,200 bp` and BLAST hits to `>= 85%` identity keeps the core structural flows crisp across the central corridor:

{{example:sankey-intermediate}}

Notice four production-grade habits working together here:

- **Smooth avoidance around spoke annotations:** `geom_link_ribbon(..., avoid = "smooth")` carves a smooth white collar around the red CDS arrow sitting along `MT108731.1`, keeping both the yellow homology ribbon and the coding feature completely legible.
- **Independent fill scales via `scale_for()`:** Assigning `id = "hits"` to ribbons and `id = "genes"` to CDS arrows lets continuous `scale_fill_identity_pct()` and discrete `scale_fill_strand()` coexist side by side with zero type collisions.
- **Explicit column spacing (`column_gap = 60`):** Setting `column_gap` in physical **millimetres (`mm`)** inside `coord_sankey()` gives the `64 kb` → `32 kb` ribbon ample horizontal space to sweep gracefully downward without kinking.
- **Clear start-anchored sequence names:** Placing `geom_seq_label(anchor = "start", label_layout = label_layout_fixed(offset_along = -4))` keeps accession strings clear of the vertical backbone lines rather than colliding over tick marks.

## Parameter ownership: `coord_sankey()` vs. `layout_sequences()` {#ownership}

Every layout option on a Sankey view lives in one unambiguous function—verified directly against `R/coord-sankey.R` and `R/layout-sequence.R`:

| Parameter | Owning function | Unit / accepted values | Purpose |
| --- | --- | --- | --- |
| `axis` | `coord_sankey()` | `"y"` (default, left/right) / `"x"` (top/bottom) | Vertical columns vs. horizontal mirrored banks |
| `column_gap` | `coord_sankey()` | Single positive scalar (`mm`) | Corridor width separating query and subject banks |
| `curvature` | `coord_sankey()` | Signed numeric scalar | Gently bends both mirrored columns uniformly |
| `fit`, `clip` | `coord_sankey()` | `"geometry"` / `"labels"`, `"on"` / `"off"` | Balances symmetric margin budgets for outer labels |
| `gap` | `layout_sequences()` | Scalar or per-sequence (`mm`) | Vertical spacing between sequences inside each bank |
| `group_by`, `group_gap` | `layout_sequences()` | `seq_groups(...)` / `mm` | Adds extra gap between phylogenetic clades |
| `order`, `orientation` | `layout_sequences()` | `seq_id` vector / named `1` or `-1` | Reorders rows and flips direction while keeping `1..L` |
| `length_mode` | `layout_sequences()` | `"proportional"` / `"equal"` | Honest base length vs. equal displayed length |
| `windows` | `layout_sequences()` | `instance_id`, `seq_id`, `start`, `end` | Crops long genomes while retaining authentic ticks |

Remember two strict view boundaries checked by `ggchord`: **`segment_gap` is unsupported on `coord_sankey()`** (multi-segment rows belong to `coord_collinear()`), and **`route = "shared"` is unsupported on `coord_sankey()`** (use `route = "curve"` or `route = "straight"`).

## Choosing `coord_sankey()` over `coord_collinear()`, `coord_chord()`, or `coord_spokes()` {#comparison}

All four views consume the exact same canonical `ggchord` S3 tables, so choose the projection that matches your biological question directly:

| Biological claim | Best view | Why `coord_sankey()` wins (or yields) |
| --- | --- | --- |
| Directed `query → subject` flows, self-repeats, asymmetric roles | `coord_sankey()` | Separates outgoing query and incoming subject banks cleanly |
| Strict ordered gene clusters across `3–8` aligned haplotypes | `coord_collinear()` | Avoids repeating every sequence twice; aligns loci vertically |
| Dense all-against-all links across `5–12` genomes | `coord_chord()` | Shared interior circle avoids steep diagonal ribbons |
| One focal genome vs. `2–5` partners with straight ticks | `coord_spokes()` | Wide angular wedges separate pairs evenly around a hub |

## Step-by-step protocol for reading any mirrored Sankey plot {#reading-guide}

When inspecting a multi-genome Sankey figure, resist scanning only the brightest ribbons. Walk through four ordered checks so you never misattribute a match:

1. **Confirm bank orientation:** Identify which side holds queries (`"left:<seq_id>"` — left column or top row) and which side holds subjects (`"right:<seq_id>"` — right column or bottom row).
2. **Trace one ribbon start-to-end across the corridor:** Check exact tick marks at the query exit edge (`start..end`) and again at the subject landing edge (`start2..end2`); identical backbone colours on both banks represent two copies of the exact same molecule.
3. **Spot self-links versus inter-genome hits:** Horizontal bands connecting matching colours (`A → A`) indicate paralogs, tandem duplications, or conserved internal repeats; diagonal bands linking distinct colours (`A → B`) show cross-genome homology.
4. **Verify arrow directions on both columns:** Check each backbone arrowhead to detect any `orientation = -1` display flips, confirming that tick numbers still display genuine `1..L` coordinates in both directions.

## Why directed `query → subject` semantics prevent false interpretations {#directed-semantics}

In comparative genomics pipelines such as BLAST or MUMmer, every output row records an asymmetric pair: the first coordinate span comes from the **query** file and the second comes from the **subject** file. Single-copy views like `coord_chord()` or `coord_collinear()` draw both genomes once, which forces readers to inspect table captions or arrowheads whenever direction matters (for instance, distinguishing "isolate A mapped against reference B" from "reference B mapped against isolate A"). `coord_sankey()` solves that ambiguity structurally: **left (or top) always means query; right (or bottom) always means subject.** Even if you feed a table containing both `A → B` hits and reciprocal `B → A` hits, both directions flow transparently left-to-right across the corridor without collapsing onto each other.

## Common beginner mistakes when building your first Sankey diagram {#first-mistakes}

- **Expecting `A → B` hits to appear automatically in reverse (`B → A`):** `ggchord` never duplicates alignment records silently. If you want reciprocal best hits drawn in both directions, retain both rows explicitly in your input data frame.
- **Confusing `gap` with `column_gap`:** Remember that `layout_sequences(gap = ...)` separates *sequences stacked inside one column*, whereas `coord_sankey(column_gap = ...)` controls the *corridor width between the two mirrored columns*.
- **Omitting `fit = "labels"` on real accession names:** Accession strings like `MT108731.1` extend sideways outside both mirrored columns; finish every Sankey plot with `coord_sankey(..., fit = "labels", clip = "off")` so outer names never slice off the exported PDF edge.
- **Using `route = "shared"` borrowed from a chord ring script:** `coord_sankey()` supports only `route = "curve"` and `route = "straight"`; replace `"shared"` with `"curve"` (paired with `avoid = "smooth"` around CDS arrows).

## Practical workflow checklist for moving from toy tables to real phages {#first-checklist}

Before graduating from `first-sankey` to multi-genome publications, confirm four engineering habits: keep complete molecule lengths from FASTA headers inside your `seqs` table rather than inferring lengths from the largest BLAST coordinate; retain `strand` and `strand2` columns verbatim from `read_blast()` so future inversions stay traceable; assign explicit `id` values (`"hits"`, `"genes"`) whenever combining two `fill`-mapped layers; and verify rendered layouts at your exact target journal column dimensions (`measure_ggchord_layout()`) so `column_gap`, `gap`, and label text sizes match the final printed page.
