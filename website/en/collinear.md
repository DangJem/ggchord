When the main biological question is **gene order, local rearrangements, inversions, or physical distance**, straight parallel rulers are far easier to compare than curved arcs. `coord_collinear()` places each sequence on its own horizontal row (default `axis = "x"`) or vertical column (`axis = "y"`) while preserving exact `1..L` coordinates along every ruler.

Unlike classic single-purpose synteny plotters, `coord_collinear()` belongs to the full `ggchord` grammar: ribbons, gene arrows, transcript exons, primers, protein domains, paired duplex strands, quantitative tracks, and elbow-leader callouts all share one unified coordinate engine without forcing you to merge tables.

## Read crossings versus inversions on parallel rows {#draw}

Start with two short references **A** (`100 bp`) and **B** (`80 bp`). Their comparison table `hits` contains two forward matches: a `21 bp` match (`A 20–40` ↔ `B 30–50`) and a shorter `6 bp` match (`A 70–75` ↔ `B 10–15`).

{{example:first-collinear}}

Trace both ribbons from row **A** down to row **B**:

- **Bandwidth reflects true base span:** On **A**, `20..40` spans `21` bases while `70..75` spans `6` bases—and both widths render faithfully against their exact `1..L` tick marks.
- **A crossing reveals a relative order change:** Both ribbons are flat and untwisted because both alignments sit on the forward strand (`+` / `+`). They cross only because the `6 bp` locus appears *after* the `21 bp` locus on **A** (`70–75`) yet *before* it on **B** (`10–15`).
- **A twist reveals a reverse-strand inversion:** Whenever `strand != strand2` on a single alignment record, the ribbon twists across its own waist while keeping `start <= end` and `start2 <= end2` ascending on both ends.

## Compare three unequal spans across three rows {#multi-span}

When three sequences (**A** `120 bp`, **B** `90 bp`, **C** `60 bp`) share matches of different lengths, `geom_link_ribbon()` connects every pair proportionally. Here `A-B` spans `31 bp` on both ends, `A-C` spans `16 bp` across the middle row, and `B-C` tapers from `21 bp` on **B** down to `16 bp` on **C**:

{{example:collinear-multi-span}}

Notice three clean habits worth adopting from the very first collinear figure:

1. **Draw ribbons underneath backbones:** Placing `geom_link_ribbon()` before `geom_seq_arrow()` keeps the coloured rulers and directional arrowheads razor-sharp where ribbon ends attach.
2. **Use moderate transparency (`alpha = 0.55`):** Translucent ribbons keep crossing bands traceable even when a long-range `A-C` match sweeps behind row **B**.
3. **Name rows explicitly on the left edge:** `geom_seq_label(anchor = "start")` keeps accession names aligned vertically down the left margin without competing with interior ribbons.

## Scale up to three real bacteriophage genomes {#adapt}

Now replace the teaching table with three complete viral genomes from `genome_comparison_example`: **MT108731.1**, **MT118296.1**, and **OQ646790.1**. Flipping `OQ646790.1` via `layout_sequences(orientation = c("MT108731.1" = 1, "MT118296.1" = 1, "OQ646790.1" = -1))` untangles major crossing bands, `position_lanes_strand()` separates plus- and minus-strand CDS arrows above and below each row, and two `scale_for()` calls keep continuous `identity_pct` shading independent from discrete `strand` colouring:

{{example:collinear-intermediate}}

Verify the bottom row (`OQ646790.1`) carefully:

- Its terminal backbone arrow points **left**, and its tick ruler counts downward from `57,367` toward `1`—signalling immediately that the row is displayed in reverse orientation.
- Every CDS arrow on `OQ646790.1` keeps its true recorded biological `strand` relative to that reversed ruler.
- Every homology ribbon still connects exact recorded BLAST coordinates without rewriting a single base position.

## Choosing between `coord_collinear()` and `coord_chord()` {#comparison}

Both coordinate systems read the exact same S3 tables (`ggchord_seq_df`, `ggchord_link_df`, `ggchord_feature_df`)—you can switch between a linear strip and a circular ring simply by replacing the final `coord_*()` line. Pick the geometry that makes your core biological claim effortless to verify:

| Visual task | Preferred coordinate | Why it wins |
| --- | --- | --- |
| Gene order, operons, and physical synteny across `2–6` genomes | `coord_collinear()` | Parallel horizontal rows align loci visually like a textbook map |
| All-against-all links across `4–12` genomes with equal visual weight | `coord_chord()` | Every genome connects across one shared circular interior |
| Double-stranded DNA duplexes, overhangs, and primers | `coord_collinear()` + `layout_pair()` | Two antiparallel straight strands keep base pairs vertically registered |
| Multi-row exon/transcript isoforms and 6-frame ORFs | `coord_collinear()` | Flat horizontal lanes stay aligned with exact nucleotide ticks |
| Compact circular plasmids or ori-spanning loci | `coord_circular()` | Preserves biological ring closure across position `L → 1` |

## How `coord_collinear()` separates data tables from linear projection {#mental-model}

Before layering genes, tracks, or labels onto a synteny strip, it helps to understand the **three independent responsibilities** `coord_collinear()` enforces. First, your **data tables** stay completely untouched in canonical `ggchord` form: `reference` holds complete `1..L` molecule lengths, `hits` holds ascending alignment intervals (`start <= end`, `start2 <= end2`) plus explicit `strand` / `strand2`, and `genes` holds coding or regulatory annotations with their biological `strand`. Nothing is merged into one monolithic table, and nothing is renumbered when you flip or zoom a row.

Second, **`layout_sequences()`** decides how registered references are *ordered*, *oriented*, *spaced* (in physical millimetres via `gap`), and *scaled* (`length_mode = "proportional"` vs. `"equal"`). Third, **`coord_collinear()`** projects every layer onto straight horizontal rows (`axis = "x"`) or vertical columns (`axis = "y"`), handles row alignment (`align` or homologous `anchor`), and measures panel margins (`fit = "labels"`, `clip = "off"`).

Because those three concerns never tangle together, swapping `OQ646790.1` to `orientation = -1` automatically reverses its backbone arrow, tick ruler, gene positions, quantitative tracks, and ribbon attachments in lockstep—without editing a single row of your CSV, GFF3, or BLAST file.

## Reading real phage synteny strips like a comparative genomics reviewer {#reading-guide}

When presenting a three- to six-genome collinear figure in a manuscript, readers typically check **four scientific signals in sequence**:

1. **Row identity and polarity first:** Scan the left-margin accession labels and each row's terminal backbone arrow. A leftward arrow and descending tick labels (`57,367 → 1`) immediately warn you that one genome was reverse-complemented *for display* to minimize crossings—never mistake that flip for a sequencing artefact.
2. **Macro-collinearity via broad ribbons:** Continuous parallel bands running straight downward across neighbouring rows prove conserved gene order. Steep diagonal crossings expose translocations or order swaps between operons; hourglass twists inside a single ribbon reveal local inversions (`strand != strand2`).
3. **Divergence via colourbar steps:** Read ribbon fill against `scale_fill_identity_pct()` (`0/50/80/90/95/100%`). Bright yellow `>= 95%` cores pinpoint recently diverged or strongly conserved modules, while teal-green `75–85%` corridors often mark ancestral phage backbone regions.
4. **Local gene context inside and flanking gaps:** Unmatched white gaps between conserved ribbons are often just as biologically informative as the ribbons themselves—inspect `geom_gene()` arrows sitting in those gaps to spot accessory genes, tail-fiber switches, or horizontally transferred cassettes.

## Four beginner checks when a linear plot looks surprising {#checks}

- **Missing or reversed `seq_id` match:** Every `seq_id` in `hits` or `genes` must match `reference` verbatim, including version suffixes like `.1`. Unmatched keys fail immediately rather than dropping rows silently.
- **Coordinates outside `1..L`:** Always register full molecule lengths inside `ggchord(reference, aes(...))`—never pass a cropped maximum hit coordinate as `length`.
- **Confusing crossing ribbons with inverted matches:** Two flat crossing ribbons mean loci switched relative order between rows; one self-twisted ribbon means `strand != strand2` inside that individual alignment.
- **Mixing `bp` and `aa` on the same panel:** Keep all rows in one coordinate unit (`bp` for DNA/RNA or `aa` for proteins) unless you explicitly project coordinates beforehand.
- **Row `gap` too tight for gene lanes and ticks:** On `coord_collinear()`, `gap` is measured in physical millimetres—if upper gene arrows collide with the bottom of the row above, increase `layout_sequences(gap = ...)` to `20–28 mm` rather than shrinking arrow thickness below readable size.
- **Forgetting `fit = "labels"` on wide accession names:** Left-margin labels such as `MT108731.1` routinely extend past the bare `1..L` bounding box. Ending every collinear plot with `coord_collinear(fit = "labels", clip = "off")` expands margins automatically across any export width.

## Real-world starting point: minimal data checklist {#minimal-checklist}

Before plotting your own dataset on `coord_collinear()`, confirm three concise invariants in R: your sequence table has unique non-empty `seq_id` strings with true full `length` values; every alignment row has ascending `start <= end` and `start2 <= end2` paired with explicit `strand` / `strand2`; and every gene annotation uses canonical `"+"`, `"-"`, or `"."`. Once those three checks pass, every downstream lesson in this chapter plugs in seamlessly without reshaping tables.
