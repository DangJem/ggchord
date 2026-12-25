Protein multiple sequence alignments span twenty standard amino acids and carry up to **`log2(20)` ≈ `4.32` bits** of Shannon information per column. When `90%` of sites match a single wild-type or reference protein, colouring every cell creates heavy visual noise. Reference dot-diff mode, `alignment_differences()`, and selectable `geom_logo()` height methods turn dense protein families into crisp, readable mutation maps.

## Highlight substitutions with reference dot-diff mode {#reference-diff}

Passing **`reference = "Ref"`** inside **`geom_grid()`** prints the full amino-acid sequence along the reference row while replacing every identical residue in lower rows with quiet centered dots (`.`). Only genuine substitutions and real alignment gaps (`-`) draw colour—making point mutations jump straight out of a conserved scaffold in just six lines of code:

{{example:grid-protein-diff}}

Notice how effortlessly your eye reads every variant on `12`-column wrapped blocks: `Seq2` carries `V19I`, `Seq3` carries a deletion at column `2`, `V7I`, and `I22V`, and `Seq4` carries `V4A`, `E5D`, and `V19I`. No squinting across dozens of identical repeating tiles!

## Extract a machine-readable diff table with `alignment_differences()` {#diff-table}

Every visual dot-diff plot pairs naturally with **`alignment_differences(aln, reference = "Ref")`**—returning one tidy row per substitution, insertion, or deletion alongside exact `column`, source `pos`, `reference_letter`, `reference_pos`, and classified `difference` type (`"substitution"` vs. `"deletion"`):

{{example:grid-diff-table}}

Look how cleanly `alignment_differences()` guarantees **visual-to-table consistency**: the exact three rows returned (`Seq2` `V7I` substitution, `Seq3` col `2` deletion with `pos = NA`, `Seq3` `A10T` substitution at source residue `pos = 9`) match every coloured cell on the rendered grid verbatim—ready to export straight into a manuscript supplementary Excel or TSV table!

## Compare probability and information-content (bits) logos {#logo-methods}

`geom_logo()` ships two primary height modes (plus raw `"count"`): **`method = "probability"`** stretches every column uniformly from `0` to `1` so exact amino-acid proportions remain readable even at highly variable sites; **`method = "bits"`** scales total column height by Shannon information content (`0..4.32` bits for proteins, `0..2.0` bits for DNA), making invariant catalytic residues tower dramatically above flexible surface loops:

{{example:grid-logo-methods}}

Notice how `G1–G5`, `T7–T10`, and `V11` tower uniformly across the `bits` panel while variable column `6` (`M`/`L`) and column `11` (`V`/`I`) drop noticeably shorter—instantly exposing exact evolutionary constraint without scanning a single number table.

## How `geom_consensus()` handles ties and all-gap columns honestly {#consensus-rules}

Rather than picking one arbitrary winner alphabetically when two amino acids tie `50% / 50%` (such as `V` vs. `I` in a four-sequence alignment), `geom_consensus()` prints an honest **`+`** symbol on muted grey! Similarly, any column carrying exclusively dashes renders **`-`**. That simple transparency prevents readers from mistaking an arbitrary alphabetical tie-breaker for a conserved consensus residue.

## Choosing `reference` carefully in multi-species protein figures {#pick-reference}

Pick a `reference` sequence carrying real experimental authority: a human wild-type allele for clinical missense panels, the exact PDB crystal-structure sequence for active-site mechanism figures, or the ancestral outgroup when tracking derived clade mutations. Putting that exact row first via `layout_grid(order = c("Ref", ...))` anchors the top-down reading flow naturally.

## Checking dot-diff legibility across protein palettes {#diff-palettes}

Because dot-diff mode leaves `85–95%` of the matrix clean white (with quiet dots) and colours strictly the sparse mutant cells, bright saturated palettes like `"clustalx_static"` or `"taylor"` shine magnificently here—whereas they can occasionally feel noisy across fully coloured alignments. Dot-diff mode turns saturated biochemical colours into restrained focal highlights!

## Troubleshooting protein alignments and dot-diff views {#protein-troubleshoot}

- **Error `reference` sequence not found in alignment:** Verify the string passed to `geom_grid(reference = ...)` matches an exact `seq_id` inside your alignment (case-sensitive).
- **Silent hydrophobic black cells obscure letters:** Switch `palette = "chemistry"` to `"clustalx_static"` or a pastel named vector in `"tile_text"` mode.
- **Logo bars look surprisingly uniform across variable sites:** Confirm you set `method = "bits"` rather than the default `method = "probability"`.
- **Gap column appears tall in `probability` logo:** `geom_logo()` excludes `gap_chars` (`"-"`, `"."`) cleanly from frequencies; an all-gap column draws blank.

## Linking `alignment_differences()` substitutions to 3D structures {#pdb-mapping}

Remember that `alignment_differences()` returns both the alignment `column` and each sequence's true gap-free `pos` (and `reference_pos`). Whenever your reference row matches a PDB entry, `reference_pos` maps straight onto crystal-structure PyMOL/Chimera residue numbers—even when several homologs carry upstream N-terminal insertions!

## Exporting sharp `dot-diff` alignments for clinical mutation reports {#clinical-export}

Vector **PDF (`device = "pdf"`)** or **SVG (`svglite::svglite()`)** keeps tiny dot-diff periods (`.`), bold mutant glyphs, and hairline grid borders razor sharp inside clinical genetics reports and journal proofs—far crisper than compressed JPEG screenshots.

## Knowing when to disable `reference` dot-diff mode {#when-no-diff}

When pairwise sequence identity drops below roughly `40–50%` (such as ancient enzyme superfamilies), nearly every non-reference cell differs—meaning dot-diff turns into an almost fully coloured plot anyway while hiding conserved hydrophobic patterns shared *among* distant paralogs. Above `70%` identity, use `reference = ...`; below `50%`, keep the full biochemical matrix coloured with `"clustalx_static"` or a pastel palette!

## Why `log2(20)` makes protein logos visually richer than DNA logos {#protein-bits-math}

With only `4` DNA bases, a `100%` invariant nucleotide column peaks at `log2(4) = 2.00` bits. With `20` standard amino acids, an invariant catalytic histidine or cysteine peaks at **`log2(20) ≈ 4.32` bits**—more than twice as tall in raw information terms! Whenever comparing a promoter DNA logo directly beside its encoded protein logo in one figure, label both vertical axes cleanly so readers never assume identical physical heights represent equal bit counts.

## Auditing conservative vs. radical substitutions in dot-diff mode {#cons-vs-rad}

Once `reference = "Ref"` clears away all identical dots (`.`), your eye immediately weighs *biochemical severity* across the few coloured substitutions that remain! In `grid-protein-diff.png`, look at `V19I` (both hydrophobic aliphatic branched-chain residues, minimal physicochemical shock) versus `E5D` (both negatively charged acidic side chains) versus any switch from hydrophobic to charged (`A → K`)—colouring mutant tiles by biochemical group turns raw differences straight into functional hypotheses.

## Filtering `alignment_differences()` for clinical or functional triage {#filter-diffs}

Because `alignment_differences(aln, reference = "Ref")` returns a clean typed data frame, filtering to strictly non-gap point substitutions takes one readable line (`dplyr::filter(diffs, difference == "substitution")`), while checking deletions takes `dplyr::filter(diffs, difference == "deletion")`. Summarizing mutation burden per ortholog (`dplyr::count(diffs, seq_id, difference)`) immediately flags the most diverged lineage before you even build a tree.

## Reading `method = "probability"` logos carefully at conserved sites {#prob-caveat}

Remember the key visual caveat of `method = "probability"`: a column containing `1` sequence (`100% K`) looks just as tall (`1.0`) as an invariant catalytic site supported by `200` sequences (`200/200 K`). Whenever using `probability` logos for variable surface loops or CDR regions, pair them with a compact top `occupancy` bar track (`3.8.8`) or state `N` clearly in the subtitle so readers judge statistical support honestly.

## Verifying `reference` row order matches readers' expectations {#ref-first-order}

Although `geom_grid(reference = "Ref")` works regardless of which vertical row `"Ref"` occupies, placing it strictly at the top via `layout_grid(order = c("Ref", ...))` matches universal convention across BLAST, Clustal, and clinical variant reports. Readers naturally scan row `1` to memorize the baseline sequence before dropping downward to inspect dots and coloured mutant glyphs.

## Combining protein dot-diff grids with domain annotations {#diff-plus-domain}

Once dot-diff highlights your `5` or `10` amino-acid differences, adding one crisp `geom_feature(..., coord_space = "source", fill = NA)` box framing the catalytic motif immediately answers the most important follow-up question: *“Do those substitutions fall inside the active-site pocket or harmlessly along an exposed flexible loop?”*

## Comparing two protein cohorts cleanly with `alignment_differences()` {#cohort-diff}

Suppose you align `20` clinical isolates against one vaccine reference strain (`Ref`). Counting substitutions per isolate from `alignment_differences()` immediately highlights hyper-mutated escape variants—helping you decide which `5–8` representative strains belong in your focused main-text dot-diff figure and which belong in a supplementary overview.

## Ensuring uppercase single-letter amino-acid codes before plotting {#upper-aa}

Legacy sequence exports occasionally mix lowercase soft-masked regions (`mvtv`) with uppercase active cores (`EEVR`). Standardizing with `toupper()` before calling `as_ggchord_alignment(..., alphabet = "AA")` guarantees every canonical amino acid maps accurately to its biochemical colour and Shannon entropy bin without falling silently into grey unknown cells.

## Preserving exact amino-acid identities across exports {#aa-export-integrity}

At very small font sizes, `I` (isoleucine), `L` (leucine), and `1` can blur visually on rasterized previews; choosing vector PDF with clean sans-serif typography ensures every single amino-acid glyph stays crisp and unambiguous.
