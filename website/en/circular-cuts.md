A mark sitting at `396 bp` on a plasmid map is ambiguous unless you distinguish **recognition motifs**, **primer binding intervals**, and **exact interbase cleavage cuts**. `ggchord` separates sequence search functions from plotting layers cleanly: **`find_restriction_sites()`** and **`find_primer_bindings()`** scan raw DNA (respecting `circular = TRUE` wrap-around!), returning typed canonical tables consumed directly by **`geom_cuts()`**, **`geom_primer()`**, and **`geom_site()`**.

## Scan and plot primers and cuts directly on a real plasmid ring {#ring-scan}

Start straight from the bundled **`pUC19.fna`** FASTA file. Passing `keep_sequence = TRUE` to `read_fasta_lengths()` retains the DNA string so `find_restriction_sites()` locates `EcoRI`, `BamHI`, and `HindIII` cuts around the closed ring, and `find_primer_bindings(..., primers = primer_catalog(), circular = TRUE)` detects standard sequencing primers with authentic `5' → 3'` orientation:

{{example:circular-primers-cuts-ring}}

Notice how economical the typed S3 workflow stays: once `cuts` and `primers` are returned from the scanner helpers, `geom_primer(data = primers, id = "primers")` and `geom_cuts(data = cuts, id = "cuts")` work immediately without tedious manual column renaming—and pairing each layer with `geom_primer_label(layer = "primers")` and `geom_cuts_label(layer = "cuts")` guarantees unambiguous callout binding!

## Zoom into a multiple cloning site to inspect primer binding arrows {#binding}

Now zoom directly into the **`370–490 bp`** multi-cloning region of `pUC19` using `xlim = c(370, 490)`. Stored annotations show `M13 fwd` (`379–395 bp`, `+` strand) and `M13 rev` (`465–481 bp`, `-` strand) facing inward toward the cloning insert with arrowheads marking their exact `5' → 3'` DNA polymerization direction:

{{example:circular-primer-sites}}

Remember that `xlim` zooms visually without discarding sequence context—all base tick numbers remain faithful (`370..490`) so laboratory primers can be checked directly against Sanger sequencing traces!

## Read staggered cleavage boundaries at single-base resolution {#boundaries}

Zoom tighter to bases **`394–403`** around the **EcoRI** recognition motif (`GAATTC`, spanning `396–401 bp`). Notice the exact geometric distinction enforced by `ggchord`:

- **Cell coordinates (`1..L`)** locate individual bases (`pos = 396` marks the first recognized `G`).
- **Interbase cut boundaries (`0..L`)** count *preceding bases* (`0` lies immediately before base `1`): the top-strand nick falls right after base **`396`** (`cut_top = 396`, between `G` and `A`), while the bottom-strand nick falls right after base **`400`** (`cut_bottom = 400`, creating the classic 4-nt `5'` overhang!). An `NA` boundary honestly records an unknown cut position rather than guessing.

{{example:circular-cut-detail}}

## Compare `geom_cuts()` shape presets on a zoomed MCS {#cut-shapes}

By default, `geom_cuts()` draws `shape = "tick"`—separating top-strand and bottom-strand nicks cleanly. Verified directly against `R/`, `geom_cuts()` supports **`"block"`, `"diamond"`, `"arrow"`, `"lollipop"`, `"circle"`, and `"tick"`** (not `"line"`). Compare `"tick"` versus `"diamond"` side by side across `pUC19 375–475 bp`:

{{example:circular-cut-shapes}}

Use **`shape = "tick"`** whenever inspecting **staggered overhangs** at single-base zoom (`circular-cut-detail`); switch to **`shape = "diamond"`** or **`"lollipop"`** on crowded full-plasmid overviews where bold point markers stay visible from across a conference slide!

## Summary table of restriction-cut and primer controls {#cuts-table}

| Function | Key arguments | Output / purpose |
| --- | --- | --- |
| `read_fasta_lengths()` | `keep_sequence = TRUE`, `alphabet = "DNA"` | Retains raw DNA for scanning functions |
| `find_restriction_sites()` | `enzymes = c(...)`, `circular = TRUE` | Returns canonical `cuts` table with `cut_top`/`cut_bottom` |
| `find_primer_bindings()` | `primers = primer_catalog()`, `circular = TRUE` | Returns canonical `primers` table with strand polarity |
| `geom_cuts()` | `shape` (`"tick"`, `"diamond"`, `"lollipop"`, `"block"`, `"arrow"`, `"circle"`) | Renders cleavage boundaries cleanly |
| `geom_primer()` | `shape = "arrow"`, `position = position_offset(...)` | Renders `5' → 3'` sequencing or PCR primer arrows |

## Diagnosing missing cuts, primer mismatches, and shape errors {#cuts-troubleshoot}

- **Error `cut shape must be block or diamond or arrow or lollipop or circle or tick`:** Replace unsupported names like `"line"` with `"tick"` or `"diamond"`.
- **Site spanning `L → 1` is missing:** Pass **`circular = TRUE`** explicitly to both `find_restriction_sites()` and `find_primer_bindings()` (and mark `as_ggchord_seq(..., topology = "circular")`).
- **Scanner complains that DNA sequence is missing:** Re-read your FASTA with **`keep_sequence = TRUE`**—plotting tables containing only `seq_id` and `length` intentionally never trigger hidden disk searches.
- **Dense MCS enzyme labels overlap along `396–450 bp`:** Put `geom_cuts_label()` inside `label_layout_repel(region = "inside", offset = 4)` while placing `geom_primer_label()` on `region = "outside"` (as demonstrated in `circular-workflow-files`), cleanly splitting the two label families across opposite sides of the double-strand rail!

## Filtering for unique single-cut cloning enzymes in real projects {#unique-cuts}

During molecular cloning, the most valuable diagnostic question is **not** "where does every enzyme cut?"—it is **"which enzymes cut the plasmid *exactly once* inside the multiple cloning site?"** Because `find_restriction_sites()` returns one clean typed row per cut event, finding unique single-cutters takes just two readable `dplyr` lines: `cuts |> dplyr::add_count(enzyme) |> dplyr::filter(n == 1)`. Plotting strictly single-cutters avoids drowning the plasmid ring under `15` uninformative `4`-cutter ticks while highlighting every practical cloning handle immediately!

## Checking methylation sensitivity and custom recognition patterns {#custom-patterns}

Beyond standard named enzymes (`enzymes = c("EcoRI", "BamHI", "HindIII", "PstI")`), `find_restriction_sites()` also accepts **`patterns = ...`** for custom IUPAC recognition motifs (such as CRISPR PAM boxes, methylation motifs like `GATC`, or engineered Golden Gate Type IIS flanking sites) and tracks **`methylation = "unknown"`** explicitly so assumptions never hide behind silent defaults. Remember that **degenerate IUPAC codes (`R`, `Y`, `N`, `W`, `S`)** match cleanly without regex boilerplate.

## Auditing primer binding specificity with `unique_only` and `min_annealed_bases` {#primer-options}

When designing diagnostic colony-PCR or Sanger sequencing primers across a new vector construct, `find_primer_bindings()` exposes two transparent guardrails right in its signature: **`min_annealed_bases = 15L`** (filters out weak short accidental matches) and **`unique_only = TRUE`** (returns strictly primers binding a single unambiguous locus around the circular plasmid). Combining both options catches off-target secondary binding sites *before* ordering oligonucleotides!

## Visual convention for distinguishing `5' → 3'` primers from coding arrows {#primer-visuals}

Keep sequencing primers visually distinct from CDS arrows so readers never confuse a `20 nt` oligonucleotide with a `1,000 bp` gene: place primers strictly **outside** the double-strand backbone (`position = position_offset(4)`), colour them with a restrained accent hue (such as deep violet `#762A83` across `circular-primers-cuts-ring` and `circular-workflow-files`), and keep thick gene bars **inside** the backbone (`side = "inside"`). That spatial separation makes plasmid cloning verification effortless at a single glance.

## Why `geom_cuts()` separates `cut_top` and `cut_bottom` honestly {#overhang-honesty}

Many plasmid viewers collapse a 6 bp restriction motif down to one crude midpoint tick—hiding whether an enzyme leaves a **`5'` overhang** (`EcoRI`, `cut_top = 396 < cut_bottom = 400`), a **`3'` overhang** (`PstI`, `cut_top > cut_bottom`), or a **blunt end** (`EcoRV`, `cut_top == cut_bottom`). Keeping cell coordinates (`1..L`) strictly separate from interbase cleavage boundaries (`0..L`) lets `ggchord` render exact overhang polarity faithfully at single-nucleotide zoom—essential whenever planning sticky-end ligations or verifying reading-frame junctions!

## Reconciling `find_restriction_sites()` output with laboratory gel digests {#gel-digest}

A practical sanity check every wet-lab biologist loves: after calling `find_restriction_sites(seq_df, enzymes = "EcoRI", circular = TRUE)` on a closed plasmid, sort the returned cut positions in ascending order and compute cyclic fragment differences (remembering the wrap-around band `(L - last_cut) + first_cut`!). Comparing those predicted band sizes directly against your agarose gel digest verifies simultaneously that your FASTA sequence is complete, your plasmid topology is genuinely circular, and every annotated enzyme cut falls at the exact site observed on the bench!

## Showing both full-plasmid context and zoomed MCS cut detail with `ggchord_fusion()` {#fusion-zoom}

The clearest way to publish a cloning strategy is combining **`circular-primers-cuts-ring`** (panel A: complete closed plasmid overview) right next to **`circular-cut-detail`** (panel B: single-nucleotide `394–403 bp` EcoRI overhang close-up) using **`ggchord_fusion()`**! Panel A tells readers where the insert sits on the vector as a whole; panel B proves exact reading-frame preservation and `5'`/`3'` overhang compatibility down to the exact interbase cleavage bond.

## Common edge cases when reading real primer catalogs {#primer-edge-cases}

- **Two nearly identical universal primers (e.g., `M13 fwd` variants) hit the exact same spot:** Filter your `primer_catalog()` subset to the exact oligonucleotide ordered by your lab so duplicate arrows do not stack awkwardly on identical base coordinates.
- **Sequencing primer binds across the `L → 1` seam:** Always verify `circular = TRUE` was passed so wrap-around annealing never disappears silently.
- **Primer arrow overlaps a neighbouring MCS enzyme label:** Keep `geom_primer()` and `geom_primer_label()` on **`region = "outside"`**, and push `geom_cuts_label()` strictly onto **`region = "inside"`**—complete radial separation guarantees zero text collisions around even the busiest cloning cassette!
- **Custom degenerate enzyme pattern returns zero hits:** Confirm uppercase DNA letters and valid IUPAC symbols inside `patterns = ...`, and check whether `methylation` or wrong strand expectation filtered out the intended recognition sequence.

## Understanding `unknown_cut = "site"` for enzymes with incomplete cleavage metadata {#unknown-cut}

Not every custom restriction pattern or literature-derived motif carries exact top-strand and bottom-strand nick positions. In `geom_cuts()`, `unknown_cut = "site"` prevents silent omission by falling back honestly to the recognition-site interval whenever strand-specific cleavage coordinates are absent. When preparing publication cloning maps, audit which rows triggered this fallback before finalizing your figure so readers never mistake an approximate recognition box for a verified sticky-end overhang.

## Tuning `anchor`, `gap`, and `size` to separate adjacent MCS cuts cleanly {#mcs-spacing}

Inside a tight multiple cloning site, six to ten unique enzymes can sit within a span of just `60 bp`. `geom_cuts()` exposes `anchor = c("start", "end")`, radial `gap`, and glyph `size` so you can pull short tick or diamond marks slightly off the double-strand rail without hiding the exact cleavage base beneath. Pair compact cut markers with `geom_cuts_label()` or a zoomed inset panel built with `ggchord_fusion()` whenever two recognition motifs overlap by more than half their length—crowding labels onto the main plasmid ring only masks the true order of sites.

## Reproducible primer auditing with `find_primer_bindings()` mismatch controls {#primer-match-modes}

By default, `find_primer_bindings()` uses `match = "exact"`, `min_annealed_bases = 15L`, and `set = "universal"` to screen laboratory plasmids conservatively against standard sequencing primers. When verifying custom mutagenesis or overhang primers whose `5'` tails deliberately fail to anneal, keep the `3'` annealing core explicit and verify both `unique_only` behavior and `circular` topology wrapping across base `1`. Documenting the exact call parameters directly inside your plotting script guarantees that another lab member running the same FASTA recovers the identical binding table and arrow orientations.
