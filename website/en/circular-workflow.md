Building a reproducible circular plasmid or multi-ring comparison straight from raw sequence files ties every lesson in `3.6` together: **exact k-mer discovery with `find_kmer_matches()`**, **theme selection (`plasmid`, `minimal`, `dark`)**, **end-to-end FASTA scanning (`pUC19.fna`)**, and **clean pre-export layout auditing**.

## Discover shared homology blocks straight from DNA with `find_kmer_matches()` {#kmer-compare}

When comparing closely related laboratory plasmids (`pUC19`, `pBluescript II SK(+)`, `pcDNA3.1(+)` from `flagship_circular_example`) where no external BLAST table exists yet, **`find_kmer_matches(q, s, k = 19L, strand = "both")`** locates exact 19-mer runs straight inside R in under one second. Summing collinear diagonal bins cleanly feeds concentric `geom_link_ribbon()` arcs coloured by hit density:

{{example:circular-kmer-compare}}

Inspect how cleanly the real 19-mer comparison works: **2,000+ exact hits** unite the conserved cloning backbone between `pUC19` (inner) and `pBluescript II SK(+)` (middle) in bright yellow, while a smaller distinct shared cluster appears in deep purple along the upper-right corridor. Keep exact argument ownership memorized: `find_kmer_matches()` accepts `(query, subject = NULL, k, alphabet = "DNA", strand = "auto", max_matches = 5000000)`—use `dplyr::group_by()` + `filter(n() >= 80)` afterward to threshold minimum cluster support transparently rather than passing undocumented `min_len` options!

## Compare `theme_ggchord_plasmid()`, `minimal()`, and `dark()` {#themes}

Themes affect **solely non-data styling**—background canvas, typography, tick ink, and spacing—leaving every circular feature coordinate strictly untouched:

{{example:circular-themes-compare}}

Pick the preset tailored to your target medium:

- **`theme_ggchord_plasmid()` (left):** Clean white paper canvas with restrained tick ink tuned specifically for circular vector diagrams and journal supplements.
- **`theme_ggchord_minimal()` (middle):** Ultra-clean minimalist aesthetic for exploratory HTML notebooks and multi-panel `ggchord_fusion()` grids.
- **`theme_ggchord_dark()` (right):** Deep charcoal slide canvas suited for keynotes and poster screens—remember to lighten dark backbone strokes (`colour = "grey75"`) explicitly so double-strand rails remain crisp!

## Complete single-ring workflow from raw FASTA (`pUC19.fna`) {#from-files}

Putting file import, topology declaration, restriction-cut scanning, primer matching, split interior/exterior labelling, and centred plasmid titles together produces a clean, reproducible `pUC19.dna` vector diagram straight from disk:

{{example:circular-workflow-files}}

Look at the clean division of labour inside this 18-line script: **`primers`** (`pBRforEco`, `M13/pUC Reverse`, `L4440`, `Amp-R`) ride outward along `region = "outside"` with crisp horizontal elbow callouts, while **`cuts`** (`EcoRI`, `BamHI`, `PstI`, `HindIII`) stack neatly along `region = "inside"`—zero label collisions anywhere around `360°`, and every single coordinate traces directly back to `extdata/tutorial/pUC19.fna`!

## End-to-end checklist for circular & multi-ring publications {#workflow-checklist}

| Stage | Recommended functions | Key verification |
| --- | --- | --- |
| 1. Load DNA & topology | `read_fasta_lengths(..., keep_sequence = TRUE)` + `as_ggchord_seq(topology = "circular")` | Preserves raw DNA for scanners & wraps `L → 1` |
| 2. Search / compare | `find_restriction_sites()`, `find_primer_bindings()`, `find_kmer_matches()` | Pass `circular = TRUE` for single rings; log `k` and threshold |
| 3. Order & allocate | `layout_sequences(order = ...)` + `layout_ring()` | Outside-to-inside explicit order; no `gap` on innermost ring |
| 4. Layer & annotate | `geom_seq(shape = "double")`, `segments`, `position_lanes(order = "priority")` | Split `primers` (outside) vs. `cuts` (inside) cleanly |
| 5. Audit & export | `measure_ggchord_layout()`, `diagnose_ggchord()`, `ggsave()` | `issues = 0` at exact target PDF dimensions |

## Troubleshooting circular workflow pitfalls {#workflow-troubleshoot}

- **Error `unused argument (min_len = ...)` in `find_kmer_matches()`:** Filter diagonal cluster support explicitly with `dplyr::group_by()` + `filter(n() >= ...)` after calling `find_kmer_matches(q, s, k = 19L, strand = "both")`.
- **`pUC19` restriction site spanning base `1` disappears:** Check both `as_ggchord_seq(topology = "circular")` and `circular = TRUE` inside `find_restriction_sites()`.
- **Multi-ring plasmid series flips `"Inner"` outside `"Outer"`:** Declare explicit `layout_sequences(order = c("Outer", "Middle", "Inner"))` (or `seq_groups(order = ...)`).
- **Dark theme hides thin double-strand plasmid rails:** Raise backbone stroke contrast (`colour = "grey75"` or `"grey85"`) and adjust `geom_seq_label_circle_center()` text colour inside `theme()`.

## Tuning `k` and diagonal cluster thresholds in `find_kmer_matches()` {#kmer-tuning}

Exact k-mer matching bridges the gap cleanly between toy plasmids and heavy external BLAST pipelines. Pick `k` and cluster filtering thresholds thoughtfully to match expected sequence divergence:

- **Nearly identical plasmid backbones (`> 98%` identity, e.g., cloning vector families):** `k = 19L` to `25L` with `strand = "both"` delivers razor-sharp syntenic blocks in under a second with almost zero random noise (`case-circular-rings.R` uses `k = 19L`, `>= 60–80` diagonal hits!).
- **Moderately diverged phage or plasmid relatives (`85–95%` identity):** Lower `k` to `11L`–`15L` and group nearby diagonals (`round(diag / 20)`) to capture conserved blocks interrupted by point substitutions.
- **Distantly related genomes (`< 80%` identity):** Switch to external **`BLAST`** / **`MUMmer`** and ingest results cleanly with **`read_blast()`** or **`read_mummer()`** rather than stretching exact k-mers beyond their biological sensitivity!

## Always pass `strand = "both"` in `find_kmer_matches()` for inversions {#kmer-strand}

Always pass **`strand = "both"`** when comparing plasmids whose engineered cassettes might have flipped upside down (like the famous `429 bp` **`f1 ori` inversion** between `pBluescript II SK(+)` and `pcDNA3.1(+)`!). Setting `strand = "forward"` silently misses every inverted cassette on the entire plasmid, causing readers to mistake a real inversion for a deletion!

## Combining `read_genbank()` or `read_fasta_lengths()` on raw `.fna`/`.gb` files {#repro-files}

Keep raw `.fna`/`.gb` vector files untouched inside a dedicated `data/` directory, record exact `ggchord` package version, filter thresholds (`k`, `min_hits`, `min_len`), and final `ggsave()` dimensions right beside the script, and run `diagnose_ggchord()` once on the measured target PDF before sharing with collaborators. When reviewers request one extra enzyme site (`PstI` or `SpeI`) months later, you simply add one string to `enzymes = c(...)` and regenerate an identical publication-grade figure in two seconds!

## Exploring all 13 curated laboratory plasmid vectors {#catalog-pointer}

Once you are comfortable with single-ring and multi-ring mechanics across `3.6.1–3.6.11`, browse the collapsible **`plasmid-catalog`** section directly inside the `3.6` sidebar to inspect complete scripts for `pSB1C3`, `pUC19`, `pBR322`, `pBluescript II SK(+)`, `pET`, `pETDuet-1`, `pDONR`, `pcDNA3.1(+)`, `pTRE`, `pTRIPZ`, `pCAMBIA`, `pEarleyGate`, and `Cas9` vectors.

## Keeping DNA sequence ingestion fast and auditable {#fasta-audit}

When loading raw plasmid `.fna` files for `find_restriction_sites()`, `find_primer_bindings()`, or `find_kmer_matches()`, always inspect **`read_fasta_lengths(..., keep_sequence = TRUE)`** output once to verify exact sequence length, single-row `seq_id` (matching GenBank or Addgene headers cleanly without trailing spaces!), and valid DNA characters. Remember that `ggchord` **never modifies or auto-rotates DNA sequences silently during plotting**—every cut site, primer arrow, and 19-mer block traces deterministically back to the untouched file on disk.

## Choosing between `find_kmer_matches()` and `read_blast()` for multi-ring plasmids {#kmer-vs-blast}

- **Use `find_kmer_matches()`** when comparing closely related engineered vectors inside R with zero external dependencies (`pUC19` / `pBluescript II SK(+)` / `pcDNA3.1(+)` run in `< 1 s`!).
- **Use `read_blast()` / `read_mummer()`** when sequences contain substantial point divergence (`< 85%` identity), indels inside coding frames, or span multi-megabase chromosomes where gapped local alignments outperform exact k-mer runs!

## Verifying complete circular workflows before journal submission {#final-circular-check}

Before sending any plasmid or multi-ring PDF to a journal, walk through five quick final checks: confirm `topology = "circular"` and `circular = TRUE` were passed to every DNA scanner; confirm origin-spanning annotations use `segments` rather than `start = 1, end = L`; verify `layout_sequences(order = ...)` declares explicit outside-to-inside ordering for every multi-ring plot; run `diagnose_ggchord()` at the exact submission PDF dimensions (`issues = 0`); and check a grayscale preview so strand, cassette, and track hierarchies stay crystal clear without relying exclusively on colour.

## Choosing between `alphabet = "DNA"` and protein alphabets in `find_kmer_matches()` {#kmer-alphabet}

The full signature `find_kmer_matches(query, subject = NULL, k, alphabet = "DNA", strand = "auto", max_matches = 5000000)` lets you keep nucleotide and amino-acid discovery inside one consistent tibble pipeline. For plasmid comparisons, `alphabet = "DNA"` with `k` between `11` and `15` offers a sharp balance between speed and sensitivity, while `strand = "auto"` automatically examines both forward and reverse-complement strands for DNA inputs. Always verify the returned strand column and match density before chaining diagonal hits into broad homology ribbons so accidental inverted-repeat fragments are not mislabeled as direct collinearity.

## Keeping `max_matches` bounded when screening large bacterial chromosomes {#kmer-max-matches}

Short `k`-mers explode combinatorially on multi-megabase chromosomes or low-complexity tandem arrays. Rather than letting an overly small `k` exhaust memory silently, `find_kmer_matches()` enforces `max_matches = 5000000` as a safety ceiling. If a real chromosome scan hits that ceiling, raise `k` (for example from `11` to `17` or `21`), filter obvious homopolymer regions upstream, or use dedicated whole-genome aligners like MUMmer or BLAST and import the finished alignment table into ggchord via `read_mummer()` or `read_blast()`.

## Archiving raw sequences, software versions, and figure code together {#workflow-archive}

A publication-ready circular plasmid workflow never modifies raw `.fna` or `.gb` source files by hand to tidy up a label or trim a noisy repeat. Instead, keep raw sequence inputs immutable in a dedicated `data-raw/` or `examples/` folder, perform every filtering, strand normalization, and label curation step inside explicit `dplyr` verbs in your R script, and record `sessionInfo()` alongside the final vector PDF and PNG exports. Six months later during peer review, rebuilding the exact plasmid atlas after adding one new sequencing primer takes seconds instead of detective work.

## Rapid visual QA before exporting circular figures with `theme_ggchord_plasmid()` {#theme-qa}

As a final five-second check before saving, swap briefly through `theme_ggchord_plasmid()` and confirm four fundamentals: the figure keeps a balanced `1:1` aspect ratio with no squished ring, every outer label clears the panel border inside `ggsave()` dimensions, legend titles state explicit units or categories without redundant prefixes, and the plasmid origin (`1 / L`) reads cleanly alongside the selected `start_angle` and `direction`. That tiny discipline turns ad-hoc exploration plots into consistent, manuscript-ready figures.
