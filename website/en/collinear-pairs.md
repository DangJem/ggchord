When designing primers, inspecting restriction overhangs, or verifying base-level mismatches, you need to see **both antiparallel strands of a DNA duplex simultaneously** with exact 5′ and 3′ ends. Inside `coord_collinear()`, **`layout_pair()`** splits a single registered reference into two coordinated parallel tracks—representing the `"first"` and `"second"` strand members—while preserving one shared `1..L` source coordinate system.

## Expand complementary strands and mark a staggered EcoRI cut {#pair-complement}

Start from one `18 bp` DNA sequence. Calling **`as_ggchord_residues(..., alphabet = "DNA", pair = "complement")`** expands the top strand (`pair_member = "first"`) together with its Watson–Crick complement (`pair_member = "second"`), preserving case and ambiguous nucleotides. Because the helper returns a canonical `ggchord_residue_df` table, `geom_residue(data = bases, inherit.aes = FALSE)` reads every required column automatically.

Adding **`layout_pair(gap = 3.2)`** places both strands symmetrically across the row axis, **`geom_cuts()`** marks the staggered EcoRI cleavage using **interbase boundaries (`boundary = 7`, `boundary2 = 11`)**, and **`annotation_seq_ends()`** adds antiparallel 5′/3′ end-caps and polarity labels automatically:

{{example:collinear-pair-strands}}

Pay close attention to the EcoRI cut coordinates: `boundary = 7` sits *between bases 7 and 8* on the first strand (`G^AATTC`), and `boundary2 = 11` sits *between bases 11 and 12* on the second strand (`CTTAA^G`). Using interbase boundaries (`0..L`) avoids inventing fake fractional residue positions like `7.5`.

## Swap strand display order with `layout_pair(order = ...)` {#pair-order}

By default, `layout_pair()` draws `order = c("first", "second")` (top strand above, complementary strand below) with `orientation = c(1, -1)` so antiparallel 5′/3′ polarity matches molecular biology textbooks. Passing `order = c("second", "first")` flips which member sits on top without altering any base coordinate or complement pairing:

{{example:collinear-pair-order}}

Notice how `annotation_seq_ends()` updates both rows automatically: in the bottom panel, the `3' → 5'` strand sits on top and the `5' → 3'` strand sits beneath it, keeping every vertical base pair perfectly registered.

## Attribute primers and features explicitly via `pair_member` {#pair-member}

Once `layout_pair()` is active on a reference, every layer follows one unambiguous attribution contract so no oligonucleotide or SNP ever lands silently on the wrong strand:

- **Backbone layers (`geom_seq()` / `geom_seq_arrow()`):** Draw **both** strand lines by default when `pair_member` is omitted (pass `shape = "none"` when showing residue tiles alone, or `pair_member = "first"` to draw one backbone only).
- **Single-strand annotation layers (`geom_gene()`, `geom_feature()`, `geom_primer()`, `geom_site()`, `geom_residue()`):** Must identify `"first"`, `"second"`, or `"both"` via `pair_member` (either as a mapped column or a fixed parameter). Omitting `pair_member` on an unattributed annotation layer raises an immediate error.

Below, forward and reverse PCR primers attach explicitly to opposite duplex members using `geom_primer()`:

{{example:collinear-pair-features}}

Look closely at the arrows: `Fwd` (`2–9`, `strand = "+"`) binds to `pair_member = "first"`, while `Rev` (`16–23`, `strand = "-"`) binds cleanly to `pair_member = "second"`.

## Visualize explicit mismatched duplexes {#pair-mismatch}

Instead of letting `pair = "complement"` derive a perfect Watson–Crick complement, you can pass a second observed sequence string into `as_ggchord_residues(..., pair = second_seq, pair_order = "aligned")` (or `"reverse"`). Pairing it with `geom_site(aes(pair_member = pair_member))` flags an exact mismatch position (here base `6`, `G:A` mismatch) directly above the affected strand:

{{example:collinear-pair-mismatch}}

## Understanding interbase boundaries (`0..L`) versus residue indices (`1..L`) {#interbase-rules}

One subtle source of off-by-one bugs in molecular biology plotting is confusing **residue indices** with **cleavage boundaries**. `ggchord` keeps both concepts strictly distinct across every duplex and circular map:

- **Residue indices (`1..L`)** point *onto* individual nucleotide tiles (`A`, `T`, `G`, `C`). Base `1` is the first nucleotide, and base `L` is the last. Use residue indices for `geom_residue()`, `geom_site()` (SNPs, mismatches, methylated bases), and `geom_primer()` binding spans (`start <= end`).
- **Interbase boundaries (`0..L`)** point *between* adjacent nucleotides. Boundary `0` lies immediately before base `1`, boundary `7` lies strictly between base `7` and base `8`, and boundary `L` lies immediately after base `L`. Use interbase boundaries for **`geom_cuts()`** (`boundary` and `boundary2`) so a staggered EcoRI cut (`G^AATTC`) sits precisely on the phosphodiester bond rather than masking base `7` or base `8`.

Because `layout_pair()` draws both strands vertically registered over the exact same `1..L` x-axis, you can inspect the exact `4 nt` 5′ overhang between `boundary = 7` on the first strand and `boundary2 = 11` on the second strand directly against the coloured nucleotide tiles.

## Practical design tips for publication-grade DNA duplex figures {#duplex-tips}

1. **Choose `gap` based on whether annotations sit between or outside strands:** Bare paired residues read crispest at `gap = 2.8–3.4 mm` so Watson–Crick pairs visually associate as rungs of a ladder. When adding `geom_primer()` arrows or restriction cut labels between or beside strands, widen `gap` to `4.2–5.5 mm` so arrows never clip nucleotide letters.
2. **Use `geom_seq(shape = "none")` for residue-tile diagrams:** Solid backbone lines running straight through the middle of nucleotide tiles make `A`/`T`/`G`/`C` letters noisy. Suppressing the backbone stroke lets the coloured nucleotide tiles and antiparallel `5'`/`3'` end-caps carry the entire silhouette cleanly.
3. **Audit ambiguous IUPAC bases and case preservation:** `as_ggchord_residues(..., pair = "complement")` honours lowercase soft-masked nucleotides and IUPAC ambiguity codes (`R`, `Y`, `N`, etc.) faithfully, turning `R` into `Y` and `N` into `N` rather than silently coercing unknowns to gaps.
4. **Always inspect `pair_member` when highlighting one strand only:** Never assume a `geom_primer()` or `geom_site()` layer belongs to the top strand implicitly. Explicitly setting `pair_member = "first"` or `"second"` (or mapping a `pair_member` column) guarantees every assay oligo binds the exact biological strand your PCR protocol targets.
5. **Resize duplexes carefully so nucleotide letters stay legible:** Once a sequence grows longer than roughly `40–60 bp` inside a single `160 mm` column, individual residue letters become too tiny to read (`< 5 pt`). Crop down to the focal enzyme site or primer locus using `layout_sequences(windows = ...)`—combining `windows` with `layout_pair()` keeps true plasmid coordinates (`1..L`) visible right beside legible nucleotide bases.

## Common `layout_pair()` errors and fast fixes {#pair-errors}

- **Missing `pair_member` error on an annotation layer:** Add `pair_member = "first"`, `"second"`, or `"both"` directly on `geom_primer()`, `geom_site()`, `geom_gene()`, or `geom_feature()`, or include a `pair_member` column mapped inside `aes()`.
- **Inverted overhang confusion:** Remember `orientation = c(1, -1)` marks the bottom strand `3' ← 5'`, yet coordinates `boundary` and `boundary2` still reference the exact same `0..L` source frame from left to right.
- **Combining mismatched sequences of unequal length:** When passing a custom character string into `pair = second_seq`, ensure both strings share the exact same length `L` registered in `ref`; otherwise pad known gaps explicitly as `"-"` so every vertical pair aligns truthfully.

## Reference summary of `layout_pair()` controls {#pair-reference}

| Control | Function | Default / options | Purpose |
| --- | --- | --- | --- |
| `pair` | `as_ggchord_residues()` | `"complement"` or named character vector | Generates or supplies the paired partner strand |
| `pair_order` | `as_ggchord_residues()` | `"aligned"` / `"reverse"` | Interprets a supplied second sequence forward or reversed |
| `gap` | `layout_pair()` | Physical `mm` (default `2`) | Vertical separation between paired strand tracks |
| `order` | `layout_pair()` | `c("first", "second")` / `c("second", "first")` | Controls which strand sits on top |
| `orientation` | `layout_pair()` | `c(1, -1)` | Marks antiparallel polarity ends accurately |
| `pair_member` | Annotation layers | `"first"`, `"second"`, `"both"` | Prevents silent strand misplacement |
| `boundary`, `boundary2` | `geom_cuts()` | Interbase `0..L` integers | Marks blunt or staggered restriction cuts honestly |

Note that `layout_pair()` applies exclusively to linear sequences inside `coord_collinear()` (or paired circular views when appropriate) and preserves the exact `1..L` residue domain—making it safe to combine with `layout_sequences(windows = ...)` when zooming onto a single restriction locus inside a much larger plasmid.

## Checklist for primer, overhang, and duplex verification figures {#pair-checklist}

Before exporting a duplex figure for a methods section or supplementary cloning plan, run through four quick visual checks:

1. **Verify both `5'` and `3'` ends on every displayed fragment:** Antiparallel strands must read `5' → 3'` on the top strand and `3' ← 5'` on the bottom strand when `order = c("first", "second")`. When flipping display order with `order = c("second", "first")`, confirm the end tags swap cleanly with their strands.
2. **Verify cleavage overhang length by counting coloured tiles:** For EcoRI (`G^AATTC`), confirm exactly `4` unpaired nucleotides (`A`, `A`, `T`, `T`) sit between the first-strand `boundary = 7` cut tick and the second-strand `boundary2 = 11` cut tick.
3. **Confirm primer arrowheads match template polarity:** A forward primer bound to `pair_member = "first"` extends left to right (`strand = "+"`), while a reverse primer bound to `pair_member = "second"` extends right to left (`strand = "-"`).
4. **Match nucleotide font readability to physical PDF width:** At `160 mm` single/double-column width, aim for `12–40 bp` per displayed duplex row (using `layout_sequences(windows = ...)` for larger constructs) so every letter (`A`, `T`, `G`, `C`) prints sharply at `>= 6 pt` without blurring in PDF viewers or print proofs.

## Adding tick rulers and primer labels cleanly to duplexes {#duplex-polish}

When turning a bare duplex check into a publication figure, remember to re-enable subtle local ticks (`scale_seq_continuous(breaks = seq(1, 24, by = 5))`) only when readers need to read residue coordinates directly off the image—otherwise hiding ticks via `guide = "none"` keeps the staggered cleavage cut and coloured bases uncluttered. For primer-binding diagrams carrying `Fwd` and `Rev` names, keep `geom_primer()` on the outer side of each strand (`gap = 4.2`) and pass `geom_feature_label()` or `geom_primer_label()` to print exact Tm, length, or oligo IDs without obscuring the binding nucleotides directly beneath.

Notice also that `geom_cuts()` supports **`shape = "tick"`**, **`"arrow"`**, or custom colours—using muted terracotta (`#B54F39`) makes restriction cleavage bonds jump off the page even against four-colour nucleotide tiles.
