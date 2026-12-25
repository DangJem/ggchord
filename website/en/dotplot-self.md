Comparing a single sequence against *itself* turns `coord_dotplot()` into an X-ray scanner for genome architecture. Every self-dotplot features an unbroken `45°` main diagonal running from `(1, 1)` to `(L, L)` where every base matches itself—and **every off-diagonal line reveals an internal repeat, duplication, palindrome, or low-complexity tract** inside that molecule.

## Spot direct versus inverted internal repeats {#direct-inverted}

Look at this `186 bp` synthetic plasmid (`PlasmidX`) carrying **one direct repeat pair** (`24 bp`, both `+`) and **one inverted repeat pair** (`22 bp`, second copy reverse-complemented). Scanning with `find_kmer_matches(seq_df, seq_df, k = 7, strand = "both")` and mapping `aes(colour = direction)` produces an unmistakable symmetric atlas:

{{example:dotplot-self-repeats}}

- **Off-diagonal rising blue lines (`direction == "+"`):** **Direct repeats** appear as symmetric parallel stripes offset equally above and below the main diagonal—the exact horizontal or vertical distance from the main diagonal tells you how many bases separate the two copies!
- **Off-diagonal falling terracotta lines (`direction == "-"`):** **Inverted repeats** run perpendicular to the main diagonal. Whenever an inverted line actually *touches* the main diagonal, you have spotted a **perfect palindrome** (such as a restriction site hairpin or rho-independent terminator stem-loop!).

## Raw `geom_dotplot_point()` versus 2D binned tiles on real `pUC19` {#binned-self}

On a small synthetic sequence with a few hundred hits, plotting every exact `k`-mer via `geom_dotplot_point()` stays razor sharp. Now scale up to real `pUC19.fna` (`2,686 bp`, **`2,786` exact `9`-mer hits** across both strands). Compare plotting every raw dot on the left against **150 bp 2D binned counts** (`geom_tile()` + `scale_fill_signal()`) on the right:

{{example:dotplot-self-binned}}

Notice the trade-off immediately! Raw dots preserve **single-base repeat resolution** (showing exact hairline offsets right near `1,400–1,600 bp` in `pUC19`), whereas **2D binning** turns dense repeat hotspots into immediately legible colour blocks—and scales seamlessly to `100,000+` or `1,000,000+` hits where raw vector PDF dots would bloat into multi-megabyte files.

## Recognize four classic repeat geometries on sight {#four-repeats}

| Geometry around main diagonal | Biological structure |
| --- | --- |
| Dense parallel ladder closely flanking `(i, i)` | Tandem repeat array (e.g., satellites, VNTRs, CRISPR spacer spacing) |
| Pair of isolated parallel segments far from `(i, i)` | Dispersed direct repeat (e.g., IS elements, duplicated genes, LTRs) |
| Perpendicular segment touching `(i, i)` | Palindromic stem-loop / inverted hairpin |
| Bright solid square block centered on `(i, i)` | Low-complexity homopolymer or simple motif tract |

## Symmetry check: why self-dotplots always mirror across `(i, i)` {#symmetry}

Every match `(pos, pos2)` in a true self-comparison automatically implies its mirror hit `(pos2, pos)`. That means both triangles—upper-left and lower-right—must appear as exact mirror images! If a self-dotplot ever looks asymmetric (showing an off-diagonal repeat strictly above the diagonal with blank white space below), check whether an upstream filter accidentally dropped `pos > pos2` rows or whether your input table compared two *different* versions of a plasmid rather than the exact same sequence against itself.

## Handling circular plasmids in a linear self-dotplot {#circular-note}

Remember that `coord_dotplot()` always unrolls circular plasmids along linear axes from `1` to `L`. Consequently, a direct repeat whose copy sits near `L` may stop abruptly at the right edge and resume at base `1` along the left margin—appearing as two tiny corner stubs rather than one continuous line. Whenever circular origin wrapping is central to your story, pair your self-dotplot with a `coord_circular()` ribbon overview (`3.6.6`) so readers see the unbroken closed molecule alongside exact coordinate precision.

## Choosing clean bin widths for `geom_tile()` self-matrices {#bin-width}

Aim for roughly **`20–80` bins per axis** as a sweet spot for human vision: on `2,700 bp` `pUC19`, `100–150 bp` bins yield crisp legible squares (`~18–27` bins per side); on `50–80 kb` phage genomes, `1 kb` bins (the exact width used inside `case-dotplot.R`) balance detail against clean whitespace. Avoid tiny `10 bp` tiles on large chromosomes—tiles become smaller than a single rendered pixel and introduce moiré aliasing across PNG exports.

## Troubleshooting self-dotplots quickly {#self-troubleshoot}

- **Main diagonal looks pale or broken:** Check whether an upstream `filter(pos != pos2)` accidentally stripped the diagonal or whether `k` exceeds your sequence length.
- **Huge solid block hides subtle repeats:** Mask low-complexity tandem arrays or raise `k` before plotting, and add `alpha = 0.25–0.45` so dense intersections stand out via darker ink.
- **Off-diagonal bins show faint diagonal staircase artifacts:** Adjust `bin_w` slightly or double-check that tile centers compute as `qbin * bin_w + bin_w / 2` matching `width = bin_w, height = bin_w`.
- **Inverted repeat never appears:** Confirm `strand = "both"` was passed inside `find_kmer_matches()` and map `direction` (not `strand`) to colour.

## Hiding the trivial self-diagonal cleanly when emphasizing repeats {#drop-self-diag}

When every pixel of your story concerns off-diagonal repeats—such as mapping two tiny `30 bp` LTRs at opposite ends of a `10 kb` transposon—filtering `pos != pos2` on exact `k`-mers (while stating *“main diagonal omitted for clarity”* inside the caption) clears visual dominance and frees colour contrast purely for real duplicated elements.

## Using self-dotplots to audit newly designed cloning plasmids {#qc-plasmid}

Before ordering DNA synthesis for a complex expression vector, run a quick `9`-mer self-dotplot on the complete construct! Any unexpected off-diagonal parallel lines reveal duplicated promoters, redundant linker sequences, or homologous recombination hotspots that commonly trigger plasmid instability and spontaneous deletions inside *E. coli*. Likewise, long perpendicular lines hugging the main diagonal flag strong hairpins that can stall Sanger sequencing reads or PCR primers.

## Reading the exact spacing between direct repeats directly off the axes {#repeat-distance}

On a self-dotplot showing a direct repeat pair, pick any point `(x, y)` on the upper parallel stripe: `x` gives the base coordinate of the first copy, `y` gives the matching base of the second copy, and the difference **`y - x`** equals the exact center-to-center distance separating the two copies! For example, on `PlasmidX` above, the upper blue stripe starts near `(21, 63)`, instantly telling you the two `24 bp` direct repeats sit exactly `42 bp` apart from start to start (`18 bp` spacer between them).

## Distinguishing real inverted repeats from simple AT-rich patches {#ir-vs-at}

Both an inverted repeat and a pure `AT` microsatellite produce perpendicular marks across the diagonal—yet their shapes differ unmistakably. A genuine **inverted repeat** forms one crisp, razor-thin line spanning `15–500 bp` with clean empty background flanking it. By contrast, a **low-complexity simple repeat** creates a noisy filled square or diamond patchwork packed with multiple overlapping parallel and perpendicular dots at once.

## Pairing `geom_tile()` counts with `scale_fill_signal()` sensibly {#tile-scale-tips}

When binning hits across `pUC19` or phage genomes, the main diagonal accumulates roughly `10×` to `50×` more `k`-mer starts per bin than subtle off-diagonal repeats. If the colour ramp stretches linearly up to `160` hits/bin, faint `3`-hit off-diagonal repeats all collapse into nearly identical dark navy squares. Try testing `log10` transformation (`scale_fill_signal(trans = "log10")`) or capping high diagonal counts inside your caption whenever subtle off-diagonal repeats are the real focus of your paper.

## Double-checking bin boundaries so tiles never overhang base `L` {#tile-bounds-check}

Remember the clean integer-division binning formula used in `dotplot-self-binned.R` and `case-dotplot.R`: `(pos - 1) %/% bin_w` converts one-based coordinates (`1..L`) cleanly into zero-based bin indices (`0, 1, 2, ...`). Computing tile centers as `qbin * bin_w + bin_w / 2` aligns every square tightly against `[1, L]`—preventing the subtle half-bin shift that hits scripts using `pos %/% bin_w` directly.

## Comparing two versions of the same plasmid before declaring a mutation {#self-vs-pair}

When an evolved clone suddenly loses fluorescence or fails diagnostic PCR, run two plots side by side: first a **self-dotplot** of the parental vector to map pre-existing direct repeats capable of mediating homologous deletion, and second a **pairwise dot plot** matching the evolved sequence against the parent. Seeing the deletion endpoints snap precisely onto a pre-existing repeat stripe immediately reveals the exact recombination mechanism!

## Keeping legends concise on single-sequence self-dotplots {#self-legend}

On a crisp direct-plus-inverted repeat self-dotplot, naming the `direction` colour legend cleanly (`"Direction"` with `"+"` and `"-"`) lets readers decode rising blue versus falling terracotta marks in half a second. When plotting unstranded single-colour raw hits, omit redundant constant legends entirely so the square canvas enjoys maximum visual breathing room.
