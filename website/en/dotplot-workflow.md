Real comparative genomics rarely starts from a toy `data.frame()` typed by hand. Here we walk through an auditable, file-to-figure workflow using bundled real BLAST TSV output (`read_blast()`), identity-tiered faceting (`facet_wrap()`), and clear guidance on when to hand off from `coord_dotplot()` into `coord_collinear()` or `coord_grid()`.

## Import real BLAST TSV output directly with `read_blast()` {#from-files}

Call **`read_blast()`** on the bundled phage comparison file `extdata/tutorial/MT108731.1__MT118296.1.tsv`—it parses raw BLAST columns, preserves ascending canonical bounds (`start <= end`, `start2 <= end2`), extracts `strand` and `strand2` automatically, and drops right into `geom_dotplot_segment()` without manual coordinate swapping:

{{example:dotplot-from-files}}

Inspect the resulting single-pair plot: one crisp high-identity diagonal links `MT108731.1` (`20,000–52,000 bp`) cleanly across nearly the full length of `MT118296.1` (`1–32,090 bp`), showing both the conserved core block and the exact small indel breaks near `20–27 kb`. Every single endpoint traces deterministically back to the raw TSV file on disk.

## Split high- vs. lower-identity alignments cleanly with `facet_wrap()` {#facets}

Instead of drowning weak cross-clade hits underneath bright `95–100%` diagonals, tag each row with a clean `tier` column (`Identity >= 90%` vs. `Identity < 90%`) and pass **`facet_wrap(~tier, ncol = 2)`**. Both panels share the exact same `4 × 4` phage sequence layout, letting readers compare recent conserved synteny (left) directly against older divergent fragments (right):

{{example:dotplot-facets}}

Notice how effortlessly faceting replaces manual `patchwork` juggling whenever both views share identical `seq_id` order and axis gaps—one ggplot object, one synchronized scale, one unified legend!

## Supported alignment readers for `coord_dotplot()` workflows {#readers}

| Input file format | Reader in `ggchord` | Key normalized output |
| --- | --- | --- |
| BLAST tabular (`outfmt 6` / `7`) | `read_blast(file)` | `seq_id`, `start`, `end`, `seq_id2`, `start2`, `end2`, `strand`, `strand2`, `identity_pct`, `alignment_length` |
| minimap2 PAF | `read_paf(file)` | Canonical ascending intervals + orientation + mapping quality |
| MUMmer delta | `read_mummer()` (when applicable) | Reference–query alignment blocks |
| Raw FASTA (ungapped) | `read_fasta_lengths(..., keep_sequence = TRUE)` | `seq_id`, `length`, `sequence` ready for `find_kmer_matches()` |
| Aligned FASTA (gapped) | `read_aligned_fasta(file, alphabet = "DNA")` | `$strings` vector (degap before `find_kmer_matches()`) |

## Choosing between `coord_dotplot()`, `coord_collinear()`, and `coord_grid()` {#choose-view}

Pick **`coord_dotplot()`** first when auditing **all-vs-all matrix homology**, **duplications/repeats inside one sequence**, or **raw `k`-mer divergence** across pairs with many rearrangements. Switch to **`coord_collinear()`** (`3.3`) once you want gene arrows, exon structures, and wide ribbons tying `3–6` syntenic loci together linearly. Switch to **`coord_grid()`** (`3.8`) when zooming all the way down to **individual nucleotides, amino acids, or mismatch columns** inside one conserved window.

## End-to-end reproducibility checklist before submission {#workflow-checklist}

1. Keep raw `.tsv`, `.paf`, `.fna`, and `.fasta` inputs untouched inside a versioned folder—perform every filter (`dplyr::filter()` / `filter_ggchord_links()`) openly in your R script.
2. Document `k`, `strand`, `min_identity_pct`, `min_length`, and `drop_self_links` right inside the caption.
3. Confirm `x_gap`, `y_gap`, `x_group_gap`, and `y_group_gap` use source coordinate units (`bp` / `aa`).
4. Check `ratio` (prefer `ratio = 1`) and verify `diagnose_ggchord()` reports `issues: 0` at final export inches.
5. Record `sessionInfo()` alongside final PDF/PNG deliverables so peer-review revisions rebuild identically in seconds.

## Troubleshooting real-file dot-plot pipelines {#workflow-troubleshoot}

- **Parsed BLAST links plot nothing:** Check that `seq_id` values in your `read_fasta_lengths()` table match the accession IDs inside the BLAST TSV verbatim (strip extra FASTA description text after the first space).
- **Empty `tier` facet panel:** Confirm both factor/character tiers contain at least one row before calling `facet_wrap(~tier)`.
- **Alignment lengths look off by 1 bp:** Remember `ggchord` uses **1-based closed ascending intervals** (`1..L`), matching BLAST coordinates natively without subtracting 1.
- **Mixed query/subject IDs across PAF and FASTA:** Inspect `read_paf()` column headers and verify `length` matches the real molecule span so no segment falls past `bounds`.

## What `read_blast()` normalizes automatically for dot plots {#read-blast-details}

Raw BLAST tabular files (`outfmt 6`) store minus-strand subject hits with `sstart > send`—which confuses generic plotting tools that forget to flip endpoints! Calling **`read_blast()`** reads both `outfmt 6` and commented `outfmt 7` files transparently, preserves the original coordinates inside `source_start` / `source_end` / `source_start2` / `source_end2` for auditing, normalizes canonical ascending `start <= end` and `start2 <= end2`, and extracts explicit `strand` and `strand2` flags ready to plug directly into `geom_dotplot_segment()`.

## Importing minimap2 PAF alignments cleanly with `read_paf()` {#read-paf-details}

For long-read assemblies and large bacterial chromosomes where minimap2 replaces BLAST, **`read_paf()`** ingests standard `.paf` output directly into the exact same canonical link contract. One quick detail to watch: PAF records store zero-based half-open intervals natively, and `read_paf()` converts them cleanly to `ggchord`'s one-based closed ascending integers (`1..L`) so coordinates match FASTA indices and GFF3 annotations without any off-by-one shift.

## Combining `read_blast()` alignments underneath `find_kmer_matches()` texture {#hybrid-workflow}

The richest comparative figure keeps raw exact seeds and gapped statistical alignments together inside one reproducible script: load ungapped FASTAs via `read_fasta_lengths(..., keep_sequence = TRUE)`, compute background `find_kmer_matches(seqs, k = 15, strand = "both")` (or binned density for large genomes), load statistical alignments via `read_blast()`, filter noise cleanly with `filter_ggchord_links()`, and layer faint dots underneath crisp coloured HSP segments.

## Why `facet_wrap(~tier)` beats manual multi-plot stitching {#facet-vs-stitch}

In `dotplot-facets.R`, separating `Identity >= 90%` and `Identity < 90%` HSPs takes literally **one single line** (`facet_wrap(~tier, ncol = 2)`) rather than duplicating entire `ggchord()` pipelines twice. Both panels inherit identical `x_order`, `y_order`, `x_gap`, `y_gap`, `ratio = 1`, and a single shared `Identity (%)` legend—eliminating any risk of subtle drift between the left and right plots during late-stage manuscript editing.

## Handling source provenance and immutable `data-raw/` archives {#provenance-workflow}

Never alter downloaded `.tsv`, `.paf`, or `.fna` files in a spreadsheet editor to shorten a sequence name or drop a weak row before plotting. Keep raw inputs untouched, run ID cleanup (`sub(...)` or `mutate(...)`), strand verification, and threshold filtering openly inside your R script, and run `diagnose_ggchord()` once at the target PDF size. Months later when a collaborator adds a fifth phage genome, re-running one script updates every matrix, facet, and figure caption deterministically.

## Designing a quick companion table summarizing every plotted HSP {#companion-table}

Journal reviewers reading a dense alignment dot plot frequently ask for the exact coordinates and E-values behind the three longest diagonals. Because your plotted `kept` object is already a clean, ascending, audited tibble, calling `write.csv(kept, ...)` (or saving a clean TSV inside your supplementary archive) delivers an exact machine-readable companion table matching every single line drawn on the figure verbatim.

## Stepping confidently into `3.8` sequence grids for single-base truth {#bridge-to-grid}

After `read_blast()` and `coord_dotplot()` pinpoint an intriguing inversion breakpoint or high-divergence gap around bases `20,000–20,060`, switch smoothly to `coord_grid()` (`3.8`) using the exact same `seq_id` identifiers and source coordinates. That progression—global dot-plot matrix (`3.7`) → local collinear gene context (`3.3`) → single-character sequence grid (`3.8`)—forms the complete comparative-genomics storytelling arc inside `ggchord`.

## Checking `read_blast()` output columns right after import {#blast-cols-check}

Right after calling `links <- read_blast(blast_file)`, run three one-second sanity checks before drawing a single line: verify `nrow(links) > 0`, confirm `all(links$start <= links$end & links$start2 <= links$end2)` (proving canonical ascending order), and print `range(links$identity_pct)` to verify percentages sit on `0..100` rather than `0..1`. Those three checks eliminate ninety percent of mysterious blank-plot errors upstream.

## Keeping raw `seq_id` accession strings consistent across readers {#reader-ids}

Genome databases frequently wrap headers differently across tools: a FASTA file might write `>MT108731.1 Escherichia phage`, whereas BLAST keeps only `MT108731.1` before the first space and GFF3 adds version suffixes inconsistently. Standardize accession cleanup once immediately after import inside your R pipeline so `read_fasta_lengths()`, `read_blast()`, `read_paf()`, and `read_gff()` all join cleanly on the exact same `seq_id` key.

## Documenting optional external aligner versions alongside plots {#aligner-provenance}

Because `ggchord` strictly separates alignment computation from visualization (never running hidden BLAST or minimap2 calls behind your back), paste the exact `blastn` or `minimap2` command line and software version inside a brief script comment header right beside `read_blast()`. When revisiting a project six months later or answering reviewer queries, you know with certainty both *how* the table was generated and *how* the figure rendered it.

## Adapting `dotplot-from-files.R` to your own lab sequences in five lines {#adapt-five-lines}

To swap the bundled phage demo for your own pairwise comparison: replace `blast_file` with your `outfmt 6`/`7` TSV path, supply a two-row `seqs` table from `read_fasta_lengths()`, update `x_order` and `y_order` to your two accession names, add `filter_ggchord_links()` if raw noise is dense, and adjust `ggsave(width, height)` proportionally to molecule lengths. Everything else—ascending endpoint normalization, strand slopes, stepped identity palette, and `ratio = 1`—works automatically out of the box.

## Rapid final QA across all dot-plot checklist items {#final-dotplot-qa}

Before embedding any finished dot plot in your manuscript, verify five essentials in order: both axes display clear units and tick directions (`1 → L`), `ratio` is `1` (or unequal scaling is noted explicitly in the caption), blank cells are verified true zeroes rather than missing runs or over-strict filters, all gap parameters (`x_gap`, `x_group_gap`) use real source units, and `diagnose_ggchord()` reports zero issues at the exact export inches.
