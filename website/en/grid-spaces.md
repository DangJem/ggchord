Every non-gap cell inside a multiple sequence alignment carries **two distinct coordinates at once**: its shared alignment **`column`** (identical across every row) and its own gap-free one-based **`pos`** (counting only real bases or amino acids inside that sequence). Confusing the two silently shifts motif highlights and cleavage marks whenever internal gaps appear!

## Compare `coord_space = "column"` vs. `"source"` across a real gap {#compare-spaces}

Inspect `Mut = "GGAA--CCATGCTAG"`, where two alignment dashes sit at columns `5` and `6`. Look at the dramatic difference between the two frames below: on top, **`coord_space = "column"`** (`start = 3, end = 8`) selects six fixed alignment columns (`AA--CC`); on the bottom, **`coord_space = "source"`** (`start = 3, end = 6`) selects `Mut`'s own four real bases **`3..6` (`AACC`)** and stretches the teal frame automatically across the internal gap at columns `5–6` so both biological ends stay exact:

{{example:grid-column-vs-source}}

That automatic gap-bridging projection is one of `ggchord`'s most protective design principles: you can feed real GFF3 catalytic residues, UniProt active-site coordinates, or primer bounds straight into `geom_feature(..., coord_space = "source")` without manually adding column offsets for every upstream indel.

## Translate coordinates programmatically with `map_alignment_position()` {#map-api}

Before annotating a complex protein active site, call **`map_alignment_position(aln, pts, from = "source", to = "alignment")`** to audit exact column locations across gapped rows. Look at the real output on our exact `Ref` / `Mut` alignment below:

{{example:grid-map-query}}

Read those four rows cleanly: base `5` on ungapped `Ref` maps straight to `column = 5` (`T`), whereas on gapped `Mut`, base `4` sits at `column = 4` (`A`), base **`5`** jumps straight past the two dashes onto **`column = 7` (`C`)**, and base `6` lands on **`column = 8` (`C`)**—every lookup returning `status = "available"`!

## Choosing `column` vs. `source` space by biological meaning {#when-which}

| Annotation source | Best `coord_space` | Why |
| --- | --- | --- |
| Conserved consensus motif (e.g., `HPGGPAILDQVE`) | `"column"` | Shared across all aligned sequences by homology |
| Per-column conservation, occupancy, or logo height | `"column"` | Defined per vertical alignment column |
| UniProt catalytic site numbered on one reference protein | `"source"` | Preserves the exact published residue index despite upstream gaps |
| Sequencing primer or cloning cut site on one DNA row | `"source"` | Real DNA positions never count alignment dashes |
| Intramolecular pairing arc on one alignment row | `"column"` or `"source"` | Choose `"column"` for consensus hairpins, `"source"` for one sequence's bases |

## Inspecting the exact cell table via `alignment_cells()` {#cells-table}

Calling `alignment_cells(aln)` returns the tidy one-row-per-cell table holding `row_id`, `column`, `seq_id`, `pos`, `is_gap`, `letter`, `alphabet`, and `alignment_id`. Whenever an annotation lands one column off, inspect `alignment_cells(aln)` filtered to that `seq_id`—gap cells display `is_gap = TRUE` and `pos = NA` honestly, letting you verify every shift in one glance.

## Reversing lookups: mapping alignment columns back to source residues {#reverse-lookup}

Switch `from = "alignment", to = "source"` inside `map_alignment_position()` whenever a genome-wide conservation scan highlights `column = 352` and you need to ask: *“which residue number is column 352 on our crystal-structure template?”* On gap cells, the lookup reports `pos = NA` and never fabricates a neighbouring residue index.

## Avoiding hidden coordinate drift when slicing sub-windows {#slice-warning}

Remember what happens when you slice `substr(raw_aln$strings, 316, 335)` to zoom into a `20`-column catalytic pocket: the new `as_ggchord_alignment()` starts locally at `column = 1..20` and `pos = 1..20` inside that slice! For exact publication traceability, mention the original window bounds (`cols 316–335`) right in your plot title or subtitle, or pass the full `aln` object and zoom visually with `coord_grid(xlim = c(316, 335))` whenever original residue numbers must stay printed verbatim.

## Auditing `coord_space` inside collaborative scripts {#space-discipline}

Every overlay geom (`geom_feature()`, `geom_cuts()`, `geom_site()`, `geom_link_line()`, `geom_link_ribbon()`) accepts `coord_space` explicitly. Writing `coord_space = "column"` or `coord_space = "source"` openly on every layer—even when the default matches—eliminates ambiguity for teammates reviewing your figure months later.

## Handling `NA` gap lookups safely inside downstream joins {#na-gap-safety}

Whenever mapping alignment hits back to UniProt domains or mutation VCF tables, always filter or label `is.na(pos)` rows explicitly before performing numeric range joins. Ignoring `NA` rows silently drops deletions—one of the most biologically consequential variant classes inside any comparative alignment!

## Troubleshooting coordinate-space mismatches {#spaces-troubleshoot}

- **Highlight box lands right beside the motif instead of on top of it:** Check whether an upstream gap shifted column index away from `pos`—switch `coord_space = "source"` for sequence-numbered coordinates.
- **`map_alignment_position()` complains about missing columns:** Verify your lookup table passes `seq_id` and `pos` (for `from = "source"`).
- **Frame jumps visually across two dashes unexpectedly:** That is expected, honest behavior under `coord_space = "source"`—bases `4` and `5` really sit on opposite sides of the deletion!
- **Sub-window plot shows `1..20` instead of `316..335`:** Zoom with `coord_grid(xlim = c(316, 335))` on the full alignment instead of slicing strings with `substr()`.

## Combining `alignment_cells()` with `dplyr` quality summaries {#cells-dplyr}

Because `alignment_cells(aln)` is a tidy data frame, checking exact nongap counts or spotting outlier truncated sequences takes one clean pipeline (`alignment_cells(aln) |> dplyr::count(seq_id, is_gap)`). Running that one-liner right after `read_aligned_fasta()` catches fragmented partial records before they distort consensus voting or logo heights.

## Verifying coordinate consistency before overlaying cuts or arcs {#verify-before-overlay}

When building an intricate figure combining top tracks, source-space boxes, cuts, and pairing arcs, add your single `geom_feature()` check box first, render once, and confirm its left and right edges hug the exact target letters before layering cuts and arcs on top.

## How `coord_space = "source"` handles annotations split across deletions {#split-deletions}

Imagine a real transcription-factor binding site spanning bases `3..6` (`AACC`) inside `Mut` whose alignment contains a two-base ancestral insertion (`TT`) in `Ref` right between `A` and `C`. In reality, the DNA phosphodiester backbone of `Mut` runs unbroken straight from `A4` to `C5`! Drawing `coord_space = "source"` spans the teal outline cleanly across the two alignment dashes, reminding readers that the dashes exist solely for cross-species comparison—not inside the physical molecule.

## Using `map_alignment_position()` for automated primer-placement checks {#primer-map}

When designing universal degenerate primers across a panel of `10` aligned viral sequences, pass your primer `5'` and `3'` coordinates on the reference genome straight into `map_alignment_position(aln, pts, from = "source", to = "alignment")`. The returned `column` numbers tell you instantaneously whether the `3'` anchoring base sits inside a conserved column or straddles a lineage-specific gap across any isolate.

## Auditing `is_gap` and `status` flags returned by `map_alignment_position()` {#status-flags}

Never assume every queried residue maps cleanly without checking `status`! Valid non-gap lookups return `status = "available"` alongside exact `column`, `pos`, and `letter`. Queries pointing outside a molecule's real bounds or targeting an unknown `seq_id` report explicit diagnostic status strings and `reason` values—preventing silent off-by-one or missing-annotation bugs inside automated pipelines.

## Documenting residue-number conventions for structural biology papers {#struct-numbering}

Structural papers routinely quote canonical numbering from one flagship crystal structure (e.g., *“His303”* (`His303`) in CHS, which corresponds to alignment **`column = 319`** inside `protein-aligned.fasta`). Stating both numbers once in the caption (`His303, alignment col 319`) and plotting active-site highlights via `coord_space = "source"` prevents future readers from hunting through gaps to reconcile the two coordinates.

## Comparing `alignment_cells()` across `DNA`, `RNA`, and `AA` inputs {#cells-alphabets}

Regardless of whether your alignment holds DNA bases (`alphabet = "DNA"`), RNA bases, or amino acids (`alphabet = "AA"`), `alignment_cells(aln)` guarantees the exact same tidy column schema (`row_id`, `column`, `seq_id`, `pos`, `is_gap`, `letter`, `alphabet`, `alignment_id`). Writing helper QC functions once against `alignment_cells()` lets your lab reuse identical scripts across gene promoters, ribozymes, and enzyme active sites alike.

## Handling duplicate `seq_id` occurrences via explicit `row_id` {#space-dup-rowid}

When comparing two distinct alignment copies of the exact same reference sequence (for example, showing one molecule aligned against two separate structural isoforms inside one plot), `seq_id` alone becomes ambiguous. Supplying a unique **`row_id`** on every overlay layer alongside `seq_id` lets `coord_grid()` bind every highlight box and cut marker cleanly to the intended visual row.

## Exporting mapped `column ↔ pos` cheat sheets for collaborators {#export-map-csv}

Wet-lab collaborators performing site-directed mutagenesis care deeply about exact *source* primer numbers (`His303`), whereas bioinformaticians discuss alignment *columns* (`col 319`). Exporting the clean table returned by `map_alignment_position()` bridges both teams instantaneously—ending frustrating off-by-two emails caused by upstream gaps!

## Checking `coord_space` before running `geom_cuts()` on gapped DNA {#cuts-space-check}

Restriction enzymes physically cleave phosphodiester bonds along real DNA molecules—not dashed alignment placeholders. Always confirm whether your cut coordinates come from `find_restriction_sites()` on the raw ungapped DNA (`coord_space = "source"`) or from pre-mapped alignment edges (`coord_space = "column"`) before rendering sticky-end overhangs.

## Documenting gap-free reference bounds in captions {#doc-ref-bounds}

State explicitly whenever a motif box uses `coord_space = "source"` against one reference row (for instance, *“teal box marks `Mut` bases `3..6` projected across alignment gaps”*) so readers immediately understand why the frame crosses blank gap dashes.
