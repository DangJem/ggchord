Long before you run BLAST or MUMmer, scanning exact `k`-letter word matches directly from sequence strings offers an instantaneous, assumption-free look at shared homology, repeats, and local divergence. Inside `ggchord`, **`find_kmer_matches()`** computes those exact seed coordinates in a typed tibble that plugs straight into `geom_dotplot_point()`—with zero external command-line tools required.

## Exact `find_kmer_matches()` signature and returned columns {#signature}

Verified directly against `man/find_kmer_matches.Rd`, the complete function signature is `find_kmer_matches(query, subject = NULL, k, alphabet = "DNA", strand = "auto", max_matches = 5e+06)`. Supplying `subject = NULL` runs an all-vs-all self-comparison across `query`. Crucially, **the returned tibble names the relative orientation column `direction` (`"+"` or `"-"`), not `strand`**—alongside `seq_id`, `pos`, `seq_id2`, `pos2`, `k`, and `word`:

| Argument / column | Meaning & rule |
| --- | --- |
| `query`, `subject` | Sequence tables carrying `seq_id`, `length`, and `sequence` (or named vectors) |
| `k` | Exact word length; larger `k` cuts chance noise sharply |
| `alphabet` | `"DNA"` (default), RNA, or protein (`"AA"`) |
| `strand` | `"forward"`, `"both"`, or `"auto"` (DNA checks both strands automatically) |
| `max_matches` | Safety cap (`5e+06`) preventing low-`k` memory explosions |
| Returned `direction` | `"+"` for direct word hits, `"-"` for reverse-complement hits |

## Compare `k = 5`, `k = 9`, and `k = 15` on real chloroplast DNA {#k-sweep}

Watch how dramatically `k` controls the signal-to-noise ratio on two real *Opuntia* chloroplast records (`AF191659.1` vs. `AF191658.1`, loaded via `read_aligned_fasta(fa, alphabet = "DNA")` and degapped before scanning). At `k = 5`, `3,572` hits spray a dense snowstorm of chance matches across the entire square; at `k = 9`, background dots collapse to a handful of outliers (`934` hits) while exposing the exact small gap near `600 bp`; at `k = 15`, `861` hits carve a razor-clean diagonal with zero random specks:

{{example:dotplot-kmer-compare}}

Note an important ingestion nuance caught directly from `R/`: **`read_fasta_lengths()` refuses gapped alignment FASTAs explicitly** and instructs you to call `read_aligned_fasta(file, alphabet = "DNA")` instead. Degapping `aln$strings` with `gsub("-", "", ...)` cleanly restores true unaligned molecule lengths (`894 bp` and `896 bp`) so coordinates match raw GenBank sequences verbatim.

## Catch inverted homology with `strand = "both"` {#strand-modes}

When comparing two sequences that share a reverse-complemented `32 bp` motif, leaving `strand = "forward"` misses the entire inverted block—leaving only two stray `7`-mer noise specks on the left below! Switching to **`strand = "both"`** immediately recovers all `26` reverse-complement word hits as a crisp **falling diagonal** coloured in terracotta by mapping `aes(colour = direction)`:

{{example:dotplot-strand-modes}}

Notice how clean that visual contrast is: a rising blue diagonal confirms direct conservation (`direction == "+"`), whereas a falling terracotta diagonal confirms reverse-complement conservation (`direction == "-"`). Never report a region as “absent” from a DNA dot plot until you have checked `strand = "both"` (or verified `strand = "auto"` scanned both strands).

## Practical guide to choosing `k` across sequence scales {#choosing-k}

| Sequence scale & divergence | Recommended `k` | Why it works |
| --- | --- | --- |
| Short divergent genes or motifs (`< 2 kb`) | `5`–`8` | Preserves short conserved islands before chance noise overwhelms |
| Plasmids & organelles (`2–20 kb`) | `9`–`15` | Clean diagonals in `< 1 s` with almost zero spurious hits |
| Related phages (`30–100 kb`) | `15`–`21` | Exposes synteny blocks cleanly; lower `k` (`9`–`11`) works best when binned |
| Large bacterial genomes (`> 1 Mb`) | `21`–`31` | Keeps hit count well below `max_matches` and highlights core structure |

## Understanding the random-hit math behind `k` {#k-math}

For an unbiased random DNA sequence with equal `A/C/G/T` frequencies, any single `k`-mer matches by pure chance once every `4^k` positions. Raising `k` from `5` (`1 / 1,024`) to `9` (`1 / 262,144`) slashes random hits by a factor of `256`—explaining why the *Opuntia* plot drops from a blizzard of noise to an ultra-clean diagonal in just four extra letters! Conversely, remember the trade-off with divergence: a single SNP inside an alignment breaks **`k` consecutive overlapping `k`-mers**, carving a tiny `k`-bp blank notch along the diagonal (you can literally see that exact notch around `600 bp` in the `k = 15` panel above!).

## Screening protein alignments with `alphabet = "AA"` {#protein-kmer}

Because amino acids draw from a `20`-letter alphabet rather than `4` bases, random chance drops far faster: even **`k = 3` or `k = 4`** (`1 / 8,000` to `1 / 160,000` random probability) produces remarkably crisp protein dot plots! Pass `alphabet = "AA"` explicitly inside `find_kmer_matches()`, and remember that `strand` automatically stays forward-only for amino acid inputs because proteins carry no reverse-complement strand.

## Managing `max_matches` and memory budgets responsibly {#max-matches}

Poly-A tails, microsatellites, and tandem satellites explode quadratically inside `find_kmer_matches()`: a `2 kb` homopolymer generates millions of redundant word pairs in milliseconds. The built-in `max_matches = 5e+06` ceiling stops runaway allocations loudly before freezing your R session. Whenever a genome triggers that ceiling, raise `k`, mask obvious simple repeats upstream, or switch to **2D binning** (`count(qbin, sbin)`)—the exact strategy powering `case-dotplot.R` with nearly one million `9`-mer starts.

## Why raw k-mers complement gapped HSPs rather than replacing them {#kmer-vs-hsp}

Exact k-mers capture *unbiased exact identity* with zero gap penalties or E-value cutoffs—ideal for catching short palindromes, low-complexity islands, and faint repeats that heuristic aligners drop silently. By contrast, BLAST or PAF HSPs bridge substitutions and indels into single measurable intervals with statistical support and percent identity. Layering faint `geom_dotplot_point()` seeds *underneath* crisp `geom_dotplot_segment()` HSPs delivers the best of both worlds on a single canvas.

## Troubleshooting `find_kmer_matches()` quickly {#kmer-troubleshoot}

- **Error `object 'strand' not found` inside `geom_dotplot_point()`:** Map `aes(colour = direction)`, **not** `strand`—`find_kmer_matches()` outputs `direction` (`"+"` / `"-"`).
- **Error `use read_aligned_fasta() for gapped input`:** Switch gapped alignments to `read_aligned_fasta(fa, alphabet = "DNA")` and strip `"-"` characters before scanning.
- **Zero hits returned unexpectedly:** Check uppercase/lowercase consistency, verify `length` matches `nchar(sequence)`, and try lowering `k` or setting `strand = "both"`.
- **Plot renders slowly with hundreds of thousands of dots:** Bin pairs into `150 bp` or `1 kb` tiles (`geom_tile()` / `geom_point()`) or raise `k` by `2–4` letters.

## Exact workflow when loading gapped versus ungapped FASTAs {#fasta-loading}

In practice, FASTA files come in two flavours: **raw unaligned records** (like `pUC19.fna`) and **multiple-sequence alignments** padded with `"-"` gap characters (like `opuntia-aligned.fasta`). Pass raw unaligned files straight to `read_fasta_lengths(file, alphabet = "DNA", keep_sequence = TRUE)`. Whenever a file holds alignment gaps, `ggchord` refuses it loudly in `read_fasta_lengths()` and guides you to `read_aligned_fasta(file, alphabet = "DNA")` (or `"AA"` for proteins). Stripping `"-"` from `$strings` cleanly restores true ungapped coordinates before calling `find_kmer_matches()`.

## Reading exact SNP gaps and repeat islands inside a k-mer dot plot {#snp-gaps}

Unlike gapped BLAST alignments that paper over single mismatches, exact `k`-mer plots act as unforgiving magnifying glasses for point substitutions. Whenever a diagonal line built with `k = 15` pauses for a short blank break and resumes straight along the exact same `45°` axis without any vertical step, you have detected a **point mutation (SNP)**—not a deletion! Only when the resuming diagonal steps *vertically* or *horizontally* off the previous line do you know bases were genuinely inserted or deleted.

## Reconciling `direction = "+"` vs. `"-"` with biological coordinates {#kmer-direction-coords}

Inside the tibble returned by `find_kmer_matches()`, every row records the exact starting base `pos` on `query` and `pos2` on `subject` where the shared `k`-mer word begins. When `direction == "+"`, advancing `pos` by `+1` advances `pos2` by `+1`, producing a crisp rising `45°` line of dots. When `direction == "-"`, advancing `pos` by `+1` moves `pos2` by `-1` along the reverse-complement copy, producing a falling `-45°` line—matching the exact slope convention of `geom_dotplot_segment()`.

## Filtering noisy single-hit specks before plotting wide k-mer comparisons {#filter-kmer-noise}

Even at moderate `k`, a few isolated chance hits scatter across unrelated regions of large genomes. Remember that real homology forms **clusters sharing nearly constant diagonal offset** (`pos2 - pos` for direct hits, `pos2 + pos` for inverted hits). With just two readable `dplyr` lines (`mutate(diag = ifelse(direction == "+", pos2 - pos, pos2 + pos))` followed by `add_count(seq_id, seq_id2, direction, diag) |> filter(n >= 5)`), you strip isolated random specks cleanly while keeping every genuine conserved block razor sharp.

## Handling ambiguous bases such as `N` in real sequencing reads {#ambiguous-n}

Real draft chromosomes and Sanger reads often carry stretches of ambiguous `N` characters across assembly gaps. Because `find_kmer_matches()` performs exact matching strictly over valid letters, `N`-containing windows naturally break diagonals honestly instead of inventing fake matches across unknown sequence. Leave `N` stretches intact in your raw FASTA so readers clearly distinguish sequenced homology from unsequenced gaps.

## Verifying `k`-mer runtime and memory before scaling up {#kmer-perf}

On plasmids and `50–80 kb` phages, `find_kmer_matches()` finishes in a fraction of a second with comfortable memory usage even at `k = 9` or `k = 11`. Before scanning multi-megabase bacterial chromosomes, always run a quick single-pair check starting with a conservative `k = 21` or `k = 25` and check `nrow(hits)` first. Stepping `k` downward gradually protects your workstation from hitting `max_matches` abruptly during exploratory analysis.

## Pairing exact `k`-mers with `geom_dotplot_point()` styling defaults {#kmer-styling}

Exact word matches sit tightly along consecutive base positions (`1, 2, 3, ...`). Using oversized solid points (`size = 2, alpha = 1`) turns a delicate diagonal into a chunky ribbon that swallows nearby single-base gaps. Prefer crisp `size = 0.4–0.9` with `alpha = 0.5–0.75` for clean two-sequence plots, and drop to `size = 0.35, alpha = 0.25–0.35` whenever overlaying `k`-mer texture underneath bright HSP segments.
