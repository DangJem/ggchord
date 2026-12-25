Real protein and nucleotide alignments live on disk as aligned FASTA files exported by MAFFT, MUSCLE, Clustal Omega, or BioEdit. Here is a crisp, reproducible file-to-figure workflow built straight from the bundled **`inst/extdata/tutorial/protein-aligned.fasta`** dataset—ready to swap for your own MSA in seconds.

## From real `protein-aligned.fasta` to logo + conservation grid {#from-fasta}

Read the aligned FASTA via **`read_aligned_fasta(fa, alphabet = "AA")`**, slice the ultra-conserved catalytic histidine window (`cols 316–335`), trim verbose GenBank prefixes down to clean accessions (`AAK54648.1`, `Q9MBB1`, `AAK39113.1`, ...), compute per-column Shannon conservation, and layer `geom_grid()`, `geom_consensus()`, `layout_track("cons", side = "top")`, and `geom_logo(method = "bits")`:

{{example:grid-from-fasta}}

Look at the crisp vertical storytelling across all three tiers: **`WIAHPG...DQVE`** stands rock-solid at `100%` conservation with towering `bits` letters above, while columns `16`, `18`, and `19` (`A/E/D`, `L/M`, `G/K`) immediately dip in bar height and reveal stacked alternative letters inside the logo—making evolutionary flexibility crystal clear at a single glance.

## Exact layer ordering tip: conservation track vs. `geom_logo()` {#track-logo-order}

Pay close attention to the exact layer order inside `grid-from-fasta.R`: adding **`layout_track("cons", side = "top")`** *before* **`geom_logo()`** seats the compact conservation bar snugly against the top alignment edge while letting the variable-height sequence logo crown the figure cleanly above—and adding `theme(plot.title = element_text(margin = margin(b = 12)))` keeps the main title well clear of the tallest `bits` peaks.

## Checklist before publishing any sequence grid figure {#grid-checklist}

1. Keep raw aligned FASTAs untouched; perform window slicing (`substr(...)`) and ID trimming transparently in R.
2. Document the exact original column window (`cols 316–335`) inside the title or caption whenever slicing.
3. Verify `alphabet` (`"DNA"` / `"RNA"` / `"AA"`) and report `correction = TRUE` if showing `bits` logos on small cohorts (`N < 30`).
4. Check that letters remain cleanly above `6 pt` in the exported PDF—wrap with `columns_per_line` if needed.
5. Export final figures as vector PDF/SVG so glyphs, gap dashes, and logo curves remain razor sharp at `200%` zoom.

## What `read_aligned_fasta()` validates automatically at import {#read-aln-valid}

Calling **`read_aligned_fasta(fa, alphabet = "AA")`** performs three protective checks before a single tile renders: it confirms all aligned sequences carry **identical column count**, checks every symbol against the declared alphabet (`"DNA"`, `"RNA"`, or `"AA"`), and preserves raw header text cleanly inside `$strings` alongside gap flags in `$gaps`. Catching one truncated row or stray format character at import saves hours of mysterious plotting bugs downstream.

## Trimming verbose GenBank headers cleanly without losing provenance {#trim-headers}

Public alignment files frequently ship multi-field pipe headers like `gi|14150838|gb|AAK54648.1|AF37` that bloat the left plot margin! Extracting the concise accession with `sub(".*\\|([^|]+)\\|[^|]*$", "\\1", names(raw_aln$strings))` (just as `grid-from-fasta.R` does!) gives crisp row names (`AAK54648.1`, `Q9MBB1`, `AAK39113.1`) while leaving the raw FASTA file completely untouched on disk—so you always keep full traceability back to original database records.

## Choosing between slicing with `substr()` vs. zooming with `coord_grid(xlim = ...)` {#slice-vs-zoom}

Use **`substr(raw_aln$strings, 316, 335)`** when creating compact standalone motif figures where short `1..20` local ticks stay easiest to read and you state the real range (`cols 316–335`) explicitly in the plot title (`grid-from-fasta.R`). Use **`coord_grid(xlim = c(315.5, 335.5))`** on the full alignment whenever downstream tables, PyMOL annotations, or figure captions require verbatim **original column indices (`316..335`)** printed directly underneath every residue!

## Adapting `grid-from-fasta.R` to your own DNA or RNA MSA in four lines {#adapt-msa}

To reuse this exact workflow on your own MAFFT or MUSCLE alignment: (1) point `fa` to your aligned `.fasta` path; (2) switch `alphabet = "AA"` to `"DNA"` or `"RNA"` (and change `log2(20)` to `log2(4)` in the conservation formula!); (3) swap `scale_fill_residue("AA", palette = "clustalx_static")` to `"nucleotide"` or `"purine_pyrimidine"`; and (4) adjust `columns_per_line` and `ggsave(width, height)` to match your target column count.

## Avoiding silent header collisions after trimming duplicate accessions {#dup-header-check}

Regex header trimming occasionally collapses two distinct isoforms (`XP_001.1_isoA` and `XP_001.1_isoB`) onto the exact same short string! Running `stopifnot(!anyDuplicated(names(sub_seqs)))` right after trimming guarantees `as_ggchord_alignment()` never merges or rejects rows unexpectedly—especially important when comparing closely related paralogs within one gene family.

## Scaling from `20` cols to the `60`-column CHS flagship {#scale-to-chs}

Notice how smoothly `grid-from-fasta.R` bridges straight into `case-grid.R`: both read the **exact same bundled `protein-aligned.fasta` file**, compute Shannon conservation with **`alignment_statistics()`**, and stack **`geom_consensus()`**, **`layout_track()`**, and **`geom_logo(method = "bits")`**. Stepping up simply wraps `60` columns into two `30`-column blocks (`columns_per_line = 30`), adds a discrete catalytic-motif track on `side = "bottom"`, and swaps in a soft custom pastel palette!

## Recording alignment software version and parameters alongside your script {#msa-provenance}

Just like comparative dot plots (`3.7.11`), `ggchord` never runs hidden MAFFT or Clustal alignments during plotting. Recording the exact MSA tool, version, gap-opening penalty, and trimming step as brief header comments right beside `read_aligned_fasta()` ensures full scientific reproducibility whenever reviewers ask how a key indel column was inferred.

## Verifying bundled `protein-aligned.fasta` before building your own template {#verify-extdata}

Whenever adopting `ggchord` for the first time in a new project, copy `grid-from-fasta.R` as your starting template and run it unchanged against `inst/extdata/tutorial/protein-aligned.fasta` first. Confirming that `read_aligned_fasta()`, header trimming, Shannon conservation calculation, `geom_consensus()`, `layout_track()`, and `geom_logo()` all render identically in your local R environment isolates installation issues cleanly before debugging your own FASTA formatting.

## Saving companion statistics tables right alongside exported figures {#save-msa-stats}

Inside `grid-from-fasta.R`, the exact `stats` object powering the top `Cons. (%)` bar track already carries `n_total`, `n_nongap`, `occupancy`, `consensus`, `entropy`, and `information_content`. Saving `write.csv(stats, ...)` alongside your exported vector PDF provides reviewers with exact numbers backing every peak and conserved motif shown in the figure—zero manual recalculation required.

## Choosing subset rows cleanly to keep printed alignments legible {#subset-rows}

While `alignment_statistics()` and `geom_logo()` happily summarize `500` sequences at once, printing `500` literal rows inside one PDF figure shrinks every residue tile below visibility. Compute conservation stats and logo frequencies on the **full `500`-sequence MSA** first, then select `6–12` phylogenetically diverse representatives for `geom_grid()`—and state explicitly inside the caption: *“Logo and conservation reflect full `N = 500` alignment; `10` representative rows displayed.”*

## Handling terminal overhang gaps honestly across partial reads {#terminal-gaps}

When aligning shorter Sanger amplicons or draft fragments against a full-length gene, leading and trailing dashes represent *unsequenced ends* rather than genuine evolutionary deletions. Check `margin = "row"` occupancy before interpreting edge gaps, and trim flanking unsequenced overhangs strictly in R (recording the exact trimmed window inside your script) rather than modifying raw FASTA files by hand.

## Batch-exporting multiple conserved domain windows cleanly {#batch-domains}

Large multi-domain enzymes routinely contain three or four distinct active motifs spread hundreds of columns apart. Wrapping the `grid-from-fasta.R` pipeline inside one tiny helper function `plot_window(raw_aln, col_start, col_end, title)` lets you generate matched, identically styled `20–30`-column snapshots for every motif in five seconds—guaranteeing consistent fonts, palettes, conservation limits, and logo scales across your entire supplement!

## Final pre-submission check against the CHS flagship template {#final-chs-qa}

Before locking any sequence-grid figure for publication, verify five quick items: (1) sequence IDs are trimmed cleanly and unique; (2) real alignment column bounds match the caption verbatim; (3) `scale_fill_residue()` gives crisp glyph contrast on every residue tile (pastel or `"clustalx_static"`); (4) all flanking tracks declare independent `scale_for()` scopes with explicit units; and (5) vector PDF renders razor sharp at target journal column width with `diagnose_ggchord()` reporting zero issues.

## Organizing multi-domain figure scripts inside one clean folder {#script-folder}

Store raw `.fasta` alignments read-only inside `data/` or `examples/`, keep one short reproducible `.R` script per publication figure inside `scripts/`, and write generated PDFs/PNGs to an output directory so nothing overwrites source records.

## Running a quick sanity check when updating an MSA release {#msa-update-qc}

Adding even one new homolog to a MAFFT alignment can insert a gap column upstream and shift every downstream index! Re-run `alignment_statistics()` and `map_alignment_position()` immediately after updating any MSA so figure annotations never drift silently.

## Keeping `ggchord` version logs next to published grids {#pkg-log-grid}

Capture `sessionInfo()` alongside your final figure PDF so reviewers—or your own future lab members—know the exact `ggchord` and R versions that produced every logo height, colour palette, and column tick.

## Verifying values against raw FASTA checks {#verify-stats-raw}

Pick one invariant column and one gapped column right after running `read_aligned_fasta()`, print `table(column_chars)` in R, and verify it agrees verbatim with `alignment_statistics()` and the rendered `geom_logo()` heights.

## Keeping tutorial and manuscript scripts clearly separated {#sep-scripts}

Keep short exploratory checks separate from the clean final `build-figure.R` script you archive with your paper so every manuscript image rebuilds deterministically from a single command without running throwaway tests.
