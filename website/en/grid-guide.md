When comparative analysis zooms all the way down to individual nucleotides or amino acids, switch from ribbons and dot plots to **`coord_grid()`**. Every row represents one sequence, every column represents one discrete position, and gaps, point substitutions, consensus strips, and sequence logos stay strictly aligned across every wrapped block.

## Three clean ways to feed `coord_grid()` {#ordinary}

`ggchord` keeps unaligned sequences and multiple sequence alignments conceptually distinct while letting the plotting call stay wonderfully concise. Choose whichever input matches your real biological evidence rather than padding unequal sequences with fake dashes:

1. **Ordinary unaligned grids (`as_ggchord_grid()`):** Every sequence starts at local position `1` with zero invented gaps and zero implied column homology. Pass the typed result straight into `ggchord(cells)`.
2. **Multiple sequence alignments (`as_ggchord_alignment()` or `read_aligned_fasta()`):** Every cell stores both its alignment `column` and either a true one-based source residue index `pos` or `NA` on gap cells (`"-"` or `"."`). Pass the alignment object directly to **`ggchord(aln)`** with zero `aes()`.
3. **Plain untyped data frames:** When starting from a custom `data.frame`, map `aes(seq_id = ..., pos = ..., letter = ...)` (or supply `alphabet` directly on `geom_grid()`)—gaps and arbitrary single characters render natively.

First inspect an unaligned promoter motif grid built with `as_ggchord_grid()`—notice the three unequal rows end cleanly at lengths `12`, `10`, and `14` without a single fabricated dash:

{{example:grid-unaligned}}

## Core alignment matrix, consensus, logo, and line wrapping {#alignment}

Now feed a four-sequence DNA alignment (`as_ggchord_alignment()`) straight into `ggchord(aln)` and layer `geom_grid()`, `geom_consensus()`, and `geom_logo()`. Passing `layout_grid(columns_per_line = 7, block_gap = 5)` wraps longer alignments across balanced visual rows while keeping exact column numbers locked underneath every block:

{{example:grid-basic-alignment}}

Reading from bottom to top inside each wrapped block shows the complete layered grammar: **`geom_grid()`** renders coloured residue cells and crisp white gap cells (`-`); **`geom_consensus()`** displays the majority non-gap letter per column (`+` on ties, `-` on all-gap columns); and **`geom_logo(method = "bits")`** scales stacked glyph height by Shannon information content (`method = "probability"` and `"count"` are also built in). Whenever `90%` of sites match a single reference, switch `geom_grid(reference = ...)` to dot-diff mode (`3.8.5`) so mutations leap straight off the page.

## Compare `tile_text`, `tile`, and `text` representations {#representations}

In `geom_grid()`, the `representation` parameter lets you adapt glyph density effortlessly to alignment width. Compare all three built-in choices on the exact same `10`-column DNA alignment: **`"tile_text"`** (default, bold coloured blocks with dark letters—ideal for `10–40` columns), **`"tile"`** (clean text-free colour strips—ideal for `100–300` column overviews where single letters would blur), and **`"text"`** (coloured letters on a clean white background—ideal for restrained minimalist print journals):

{{example:grid-representation-modes}}

Notice how `"text"` pairs directly with `scale_colour_residue()` (colouring the glyph stroke itself), whereas `"tile_text"` and `"tile"` pair with `scale_fill_residue()` (colouring the background cell rectangle). Including both scales safely when exploring modes guarantees colours stay consistent across every panel.

## Controlling cell `overflow` and custom `gap_chars` {#overflow-gap}

Verified directly against `man/geom_grid.Rd`, `geom_grid()` accepts `gap_chars = c("-", ".")` and `overflow = "tile"` by default. Whenever a wide `80`-column alignment squeezes onto a narrow single-column journal PDF where crisp letters would collide inside tiny cells, `overflow = "tile"` gracefully falls back to clean colour tiles instead of printing unreadable overlapping ink! When you explicitly want letters hidden on tight sub-layers, `geom_residue_text(overflow = "hide")` offers the same honest guardrail.

## Understanding when `as_ggchord_grid()` beats `as_ggchord_alignment()` {#grid-vs-aln}

Use **`as_ggchord_grid()`** for raw unaligned motifs, promoter boxes, CRISPR spacers, or primer lists whose sequences have never passed through a multiple-sequence aligner—every row simply displays its true independent bases starting from `1` without fabricating fake indels. Use **`as_ggchord_alignment()`** (or `read_aligned_fasta()`) whenever columns genuinely represent **shared evolutionary homology** inferred by MAFFT, MUSCLE, Clustal, or manual structural alignment, unlocking `geom_consensus()`, `geom_logo()`, `alignment_statistics()`, and `coord_space = "source"` gap-aware highlights.

## Keeping `ggchord()` and `geom_grid()` arguments minimal and explicit {#minimal-grid}

1. **Pass the typed object straight to `ggchord(aln)`:** Skip verbose `aes(seq_id = ..., pos = ..., letter = ...)` boilerplate whenever starting from `as_ggchord_alignment()`, `as_ggchord_grid()`, or `read_aligned_fasta()`.
2. **Hide redundant legends when letters already identify bases:** Add `guide = "none"` inside `scale_fill_residue()` whenever every cell prints its own bold character.
3. **Wrap wide alignments early:** Above `30–40` columns on a standard journal page, wrap via `layout_grid(columns_per_line = 30)` so cells stay comfortably square.
4. **Keep `coord_grid(ratio = 1)`:** Square tiles make both letters and `geom_logo()` stacks look naturally proportioned.
5. **Verify gap semantics honestly:** Never fill unequal raw sequences with trailing `"-"` just to force `geom_consensus()` to run.

## Why `geom_grid()` draws gap cells distinctly on white backgrounds {#gap-cells}

A common visual flaw in homemade alignment plots is painting `"-"` gaps in bright grey or black tiles that shout just as loudly as conserved residues. `ggchord` renders gap cells cleanly in crisp white with a centered dark dash so true sequence deletions read effortlessly as *interruptions* inside colourful conserved blocks—letting your eye spot lineage-specific indels across dozens of rows in a single sweep.

## Troubleshooting first sequence grids {#grid-guide-troubleshoot}

- **Error when passing `geom_consensus()` to an unaligned grid:** `geom_consensus()` requires aligned columns (`as_ggchord_alignment()`), not independent rows from `as_ggchord_grid()`.
- **Letters vanish inside a wide alignment:** `geom_grid()` falls back cleanly to `overflow = "tile"` when cells grow too narrow—wrap with `layout_grid(columns_per_line = 25–35)` or export slightly wider in `ggsave()`.
- **Text stays black even after calling `scale_fill_residue()`:** For `representation = "text"`, switch to `scale_colour_residue()` instead.
- **Sequences show unexpected lengths or trailing symbols:** Confirm `gap_chars` covers your aligner's gap character (both `"-"` and `"."` work by default).

## Moving smoothly from sequence overview to publication figures {#grid-roadmap}

Think of `coord_grid()` as a clean stack of modular layers built in order: start with raw sequences (`as_ggchord_alignment()` → `geom_grid()`), wrap and group rows (`layout_grid()`), pick an informative biochemical palette (`scale_fill_residue()`), summarize columns (`geom_consensus()`, `geom_logo()`, `alignment_statistics()`), add gap-aware highlights or four-side tracks (`geom_feature()`, `layout_track()`), and inspect final margins with `diagnose_ggchord()`.

## Checking unequal sequence alignment errors early {#unequal-len-guard}

Unlike `as_ggchord_grid()`, which welcomes unequal lengths (`12`, `10`, `14` bases above), `as_ggchord_alignment()` verifies that every sequence string carries the **exact same number of alignment columns**! If one sequence dropped a trailing gap inside a spreadsheet editor, `ggchord` halts immediately rather than shifting every subsequent column silently out of register.

## Verifying `alphabet` choices before styling colours {#alphabet-verify}

Always declare `alphabet = "DNA"`, `"RNA"`, or `"AA"` explicitly when constructing grids from character vectors. Declaring `"AA"` prevents letters like `E`, `L`, `M`, or `W` from rendering as unknown grey `na.value` tiles under a DNA scale, and ensures Shannon information content normalizes correctly against `log2(20)` rather than `log2(4)`.

## Why discrete grids stay honest where smoothed curves lie {#discrete-honesty}

Smooth line plots excel at megabase GC% waves, yet they blur away the exact biological unit of sequence evolution: one discrete nucleotide substitution or one single-residue active-site change. Inside `coord_grid()`, every cell reserves equal geometric area for exactly one character—never interpolating halfway between `A` and `G` or smoothing over a single-codon frameshift deletion. That crisp fidelity is why enzyme mechanism figures and clinical variant panels rely on residue grids.

## Reading RNA sequences with `alphabet = "RNA"` {#rna-alphabet}

When analyzing tRNA anticodon loops, ribozymes, or viral stem-loops, pass `alphabet = "RNA"` explicitly into `as_ggchord_alignment()` or `read_aligned_fasta()`. Uracil (`U`) replaces thymine (`T`) naturally across both residue scales (`scale_fill_residue("RNA")`) and sequence logos, while intramolecular pairing arcs (`geom_link_line(route = "arc")` in `3.8.7`) let you draw classic Watson–Crick stem-loop pairings straight over the aligned bases.

## Choosing `aligned` (`TRUE` vs. `FALSE`) explicitly on plain tables {#plain-aligned}

If your pipeline loads a custom residue tibble directly without passing through `as_ggchord_alignment()` or `as_ggchord_grid()`, both `geom_grid()` and `geom_consensus()` expose an explicit `aligned` flag. Setting `aligned = TRUE` asserts that column numbers represent true homologous positions; leaving `aligned = FALSE` guards against accidentally summarizing unaligned raw reads as if their columns were evolutionarily comparable.

## Keeping `ratio = 1.0` to prevent squished residue typography {#square-typography}

Letter glyphs such as `W`, `M`, `Q`, and `G` look crispest inside balanced squares (`coord_grid(ratio = 1.0)`). Whenever a wide `50`-column alignment looks cramped horizontally on a narrow laptop screen, resist setting `ratio = 3` just to fit one row—wrap cleanly via `layout_grid(columns_per_line = 25)` instead so every character keeps its natural proportions and effortless readability.

## Quick verification after constructing any grid object {#grid-obj-qc}

Before piling on logos, consensus rows, and tracks, inspect `head(cells)` or `dim(aln)` once in your console. Confirming that the expected sequence count, column count, and alphabet (`"DNA"`, `"RNA"`, or `"AA"`) loaded cleanly prevents cascading errors inside every downstream layer.
