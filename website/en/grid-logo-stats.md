Sequence logos and conservation tracks are only as trustworthy as the information-theory math underneath them. Here we unpack **`geom_logo()`** small-sample correction (`correction = TRUE`), **`alignment_frequencies()`**, and **`alignment_statistics()`** across both columns and rows—so every bit height and `%` conservation bar in your figure is transparent and auditable.

## Small-sample correction on `geom_logo(method = "bits")` {#logo-correction}

With only `N = 4` aligned protein sequences, raw Shannon entropy systematically *underestimates* true population diversity—making even a moderately variable site appear artificially tall in bits! Setting **`correction = TRUE`** applies the classic Schneider–Stephens small-sample correction factor `e_n`, lowering bit heights honestly when sequence count is small. Compare `correction = FALSE` (top) against `correction = TRUE` (bottom) directly on our `4`-sequence protein block:

{{example:grid-logo-correction}}

Watch those heights drop visibly from near `4.3` bits down toward `~2.0` bits under `correction = TRUE`! On large alignments (`N >= 50` sequences), the correction term shrinks close to zero automatically—so enabling `correction = TRUE` is especially valuable whenever illustrating small teaching cohorts (`N = 4–15`) honestly without overstating conservation.

## Turning Shannon entropy into a `0–100%` conservation bar track {#stats-bars}

Calling **`alignment_statistics(aln, margin = "column")`** computes `n_total`, `n_gap`, `n_nongap`, `occupancy`, `gap_fraction`, `consensus`, `majority_count`, `majority_fraction`, `entropy`, and `information_content` in a single tidy call! Normalizing `entropy` against `log2(20)` (`100 * (1 - entropy / log2(20))` for proteins, or `log2(4)` for DNA) feeds straight into **`geom_track_col()`** with a clean `scale_fill_signal()` ramp:

{{example:grid-stats-bars}}

Notice how crisply those three slightly variable columns (`4`, `5`, and `7`) dip down into teal and deep navy while all thirteen invariant columns glow bright yellow at `100%`! Note also that `scale_for(..., tracks = "cons")` locks both the `fill` colour ramp and `y` scale strictly onto the top track without disturbing the `clustalx_static` alignment tiles underneath.

## Understanding DNA vs. protein maximum bit ceilings {#bit-ceilings}

| Alphabet | Symbols (`s`) | Maximum entropy / bits | Formula for `%` conservation |
| --- | --- | --- | --- |
| `"DNA"` / `"RNA"` | `4` (`A,C,G,T/U`) | `log2(4) = 2.00` bits | `100 * (1 - entropy / log2(4))` |
| `"AA"` (proteins) | `20` standard amino acids | `log2(20) ≈ 4.32` bits | `100 * (1 - entropy / log2(20))` |

## Handling all-gap columns honestly (`entropy = NA`) {#all-gap-na}

When an alignment column carries zero non-gap residues, `alignment_statistics()` returns **`entropy = NA`** and **`information_content = NA`** rather than pretending the column is `100%` conserved! In the formula above, inspect whether `NA` should stay missing (`NA`, drawing no bar at all—most scientifically honest!) or map to `0` occupancy (`geom_track_col(aes(y = 100 * occupancy))`).

## Inspecting exact per-symbol tables via `alignment_frequencies()` {#freq-api}

Need the raw counts behind one surprising column inside `geom_logo()`? Call **`alignment_frequencies(aln)`** to pull every observed character count and frequency per column. Remember `require_alignment_id = TRUE` ensures you never accidentally pool columns belonging to two unrelated alignments inside the same summary table!

## Switching to `margin = "row"` for per-sequence QC summaries {#row-margin}

Pass `margin = "row"` inside `alignment_statistics()` to shift instantly from vertical column conservation to horizontal **per-sequence metrics**: exact `n_nongap` length, `gap_fraction`, and sequence-level composition entropy! Those exact numbers feed right into `side = "left"` and `side = "right"` row tracks (`3.8.8`), spotting truncated or low-quality fragments instantaneously.

## Choosing `"probability"`, `"bits"`, or `"count"` honestly {#three-logo-modes}

Use **`"bits"`** (ideally with `correction = TRUE` when `N < 30`) for published motif discovery and catalytic active sites where **information content** drives the biological argument. Use **`"probability"`** when comparing residue proportions uniformly across variable positions (such as CDR loops in antibodies). Use **`"count"`** during raw data auditing when you want bar heights equal to exact integer sequence counts.

## Avoiding double-counting when building `geom_logo()` {#dedup-logo}

If an alignment downloaded from a public database accidentally contains `18` identical copies of one over-sampled clade and only `2` distant homologs, both `geom_logo()` and `alignment_statistics()` will heavily reflect the dominant clade! Always document whether sequences were dereplicated (or clustered at `90%`/`95%` identity) before interpreting high bit towers as universal evolutionary constraint.

## Pairing `entropy` conservation with `occupancy` for gapped edges {#entropy-plus-occ}

Look closely at a column where `1` sequence carries `A` and `19` sequences carry `-` gaps: because only one non-gap letter exists, its *non-gap* entropy equals `0`—so raw `1 - entropy / log2(20)` reads **`100%` conservation** even though `95%` of the alignment is empty! Always check `occupancy` alongside `entropy` (or multiply conservation by `occupancy`, just as careful MSA tools do) whenever edge columns hold sparse gaps.

## Troubleshooting logo scaling and alignment statistics {#stats-troubleshoot}

- **Conservation track shows values above `100%` or below `0%`:** Confirm DNA alignments divide `entropy` by `log2(4)`, not `log2(20)` (and proteins divide by `log2(20)`).
- **`correction = TRUE` shrinks a `4`-sequence logo dramatically:** That behavior is mathematically honest—small samples cannot prove `4.32` bits of constraint!
- **Logo renders completely blank on a column:** Verify that column contains at least one non-gap character outside `gap_chars`.
- **Unaligned table rejected by `geom_logo()` or `geom_consensus()`:** `geom_logo()` requires an aligned input (`as_ggchord_alignment()`) or a precomputed frequency table; `geom_consensus()` rejects unaligned `as_ggchord_grid()` tables unless `aligned = FALSE` is set explicitly.
- **Track `fill` scale collides with alignment cell colours:** Wrap track colour and Y scales explicitly inside `scale_for(..., tracks = "cons")`.

## Auditing `majority_fraction` vs. `majority_frequency` cleanly {#maj-cols}

In `alignment_statistics()`, **`majority_fraction`** divides the top residue count by **`n_total`** (including gaps—useful for spotting heavily gapped columns), whereas **`majority_frequency`** divides by **`n_nongap`** (excluding gaps—matching `geom_logo(method = "probability")`!). Checking both columns prevents subtle reporting discrepancies between text summaries and logo heights.

## Why `correction = TRUE` uses the Schneider–Stephens factor `e_n` {#schneider-stephens}

With `N` observed sequences over an alphabet of size `s` (`4` for DNA, `20` for proteins), sampling error adds an approximate downward bias to Shannon entropy equal to `e_n = (s - 1) / (2 * ln(2) * N)`. On a `4`-sequence DNA alignment, `e_n` trims roughly `0.54` bits; on a `4`-sequence protein alignment, `e_n` trims nearly **`3.4` bits**! That huge gap explains why enabling `correction = TRUE` on small protein cohorts keeps you from presenting tiny sample sizes as rock-solid evolutionary certainty.

## Reading stacked letter order inside `geom_logo()` columns {#stack-order}

Inside every column of a `geom_logo()` plot, the most frequent residue sits largest right on top (matching `consensus` immediately below!), followed downward by rarer alternatives scaled proportionally to their observed frequency. When two letters tie equally (like `D` and `E` on a variable pocket edge), both draw equal height cleanly—letting you spot balanced polymorphism far faster than reading `geom_consensus()` alone.

## Turning `alignment_statistics()` outputs into clean manuscript tables {#stats-tables}

Beyond driving `geom_track_col()` bars above the matrix, the exact `col_stats` data frame returned by `alignment_statistics(aln, margin = "column")` makes an ideal quantitative supplementary table: reviewers can inspect exact `n_nongap`, `gap_fraction`, `consensus`, `entropy`, and `information_content` for every catalytic position mentioned in your text without estimating bar heights visually from a PDF.

## Combining conservation bars with `geom_logo()` without redundant visual clutter {#cons-vs-logo}

Remember that `geom_logo(method = "bits")` and a normalized entropy conservation bar communicate closely related quantities! Pairing **`geom_logo(method = "probability")`** (exact residue proportions at every site) together with a **`conservation %` bar track** maximizes orthogonal information without repeating identical peaks twice—just as experienced bioinformatics tools pair probability logos with conservation histograms.

## Checking `n_ambiguous` and `n_stop` columns before publishing MSA figures {#ambig-stop}

Two quiet diagnostic columns inside `alignment_statistics()` catch hidden sequence defects early: **`n_ambiguous`** spots unexpected `N`/`X` sequencing placeholders, and **`n_stop`** spots internal `*` stop codons indicative of pseudogenes or frameshift translation errors! Checking `sum(stats$n_ambiguous) + sum(stats$n_stop)` once takes half a second and protects every conservation curve from silent artifacts.

## Checking `gap_chars` consistency between `geom_logo()` and `alignment_statistics()` {#gap-chars-sync}

Most modern aligners write dashes (`"-"`), while legacy Clustal/Pfam files sometimes emit dots (`"."`) for terminal or insertion gaps. Both `geom_logo()` and `alignment_frequencies()` accept `gap_chars = c("-", ".")` by default; if your tool outputs custom placeholders such as `"~"`, pass identical `gap_chars` to *every* layer and summary helper so gap counts never diverge across panels.

## Comparing `information_content` across regions of the same protein {#ic-regions}

Because `alignment_statistics()` outputs exact per-column `information_content` in bits, computing a quick mean across two functional regions (for example, catalytic pocket vs. disordered C-terminal tail) turns visual intuition straight into a crisp manuscript statistic supporting your figure!

## Interpreting tied `consensus` (`+`) columns with logo height {#tie-plus-logo}

Whenever `geom_consensus()` displays a grey `+` tile, glancing straight up at `geom_logo()` resolves the ambiguity immediately: a `50/50` split between `E` and `D` (both acidic, likely preserving salt-bridge function!) looks vastly different biochemically from a `50/50` split between `A` and `W` (tiny hydrophobic vs. bulky aromatic!). Never report `+` as “unconserved noise” without checking which two residues tied.

## Summarizing logo sample size `N` right in subtitles {#logo-n-subtitle}

Always add a compact `N` note right beside any `geom_logo()` figure (such as `N = 8 paralogs, correction = TRUE`) so readers evaluate bit heights with full statistical honesty at a glance.

## Reporting exact entropy settings in methods sections {#report-entropy-methods}

State three numbers briefly in your manuscript methods whenever publishing conservation bars or sequence logos: the total sequence count, whether `correction = TRUE` was enabled, and whether entropy normalization divided by `log2(4)` (DNA/RNA) or `log2(20)` (proteins). That two-line transparency note guarantees full reproducibility across peer review.
