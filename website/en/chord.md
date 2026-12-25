A chord diagram arranges multiple sequences around a shared circle so that every pairwise alignment or relationship ribbon crosses a single central space. Because each sequence occupies an arc strictly proportional to its complete recorded length (`1..L`), readers can judge two facts simultaneously: where a matched region falls along its molecule, and what fraction of the entire genome, plasmid, or protein that match represents.

This opening lesson builds a chord diagram from first principles—starting with bare proportional arcs, adding one match, expanding to multiple unequal ribbons across three sequences, and finally layering stranded genes onto the same frame without merging your source tables.

## Lay out proportional reference arcs {#backbones}

Start with two short teaching sequences: **A** (`100 bp`) and **B** (`80 bp`). Passing `reference` to `ggchord()` registers the coordinate domain (`1..100` and `1..80`). Adding `geom_seq_arrow()` draws each registered reference as a scaled directional ruler, `geom_seq_label()` prints its identifier, and `coord_chord()` bends both rulers onto a circle.

{{example:first-backbones}}

Look closely at three geometric facts established even before any data link is added:

1. **Arc length preserves biological length:** Sequence A is 25% longer than sequence B (`100` versus `80`), so A occupies a visibly longer fraction of the circle. Locate tick `40` on both arcs: it sits exactly at the midpoint of B (`40 / 80 = 0.50`) and two-fifths of the way along A (`40 / 100 = 0.40`). Always supply complete molecule lengths in `reference`—never truncate `length` to the maximum coordinate in your alignment table, or every proportion on the plot becomes misleading.
2. **Every circle begins cleanly at 12 o'clock:** By default, `coord_chord()` places the first sequence at `start_angle = 0` (top, 12 o'clock) and advances counterclockwise. The default white gap between the ends of A and B keeps adjacent rulers visually distinct so tick `100` on A never runs into tick `1` on B.
3. **Backbone arrows indicate *display direction*, not gene strand:** The terminal arrowhead at the end of A (`100`) and B (`80`) shows which way the coordinate ruler runs. Later, when you reverse a sequence with `layout_sequences(orientation = -1)` to untangle crossing ribbons, this arrow flips direction together with the ticks so readers can immediately spot reversed display axes. Individual genes placed on top always keep their own biological strand (`+` or `-`).

## Connect one matched interval pair {#draw}

Now introduce a second, independent table called `hit` containing a single pairwise match linking bases `20–40` on A to bases `30–50` on B. Notice that `hit` carries no `length` column, and `reference` is untouched. `geom_link_ribbon()` reads `hit` on its own and connects the two intervals across the interior of the circle.

{{example:first-chord}}

When reading any ribbon in a chord diagram, verify both ends against the coordinate ticks:

- **One-based closed intervals:** `ggchord` uses the standard bioinformatics convention where residue positions run `1..L` and both interval endpoints are included. On A, `20..40` covers `40 - 20 + 1 = 21` bases. On B, `30..50` covers `50 - 30 + 1 = 21` bases. Because both spans are equal, both ribbon edges meet their backbones at equal angular widths relative to total molecule length (appearing slightly wider in angular proportion on the shorter `80 bp` sequence B than on the `100 bp` sequence A).
- **Ascending endpoints on both sides:** Always record `start <= end` and `start2 <= end2`. Never encode reverse-strand orientation by reversing `start` and `end`. Separate `strand` and `strand2` columns determine whether the ribbon lies flat or twists between the two endpoints.
- **Independent observation tables:** Keeping `reference` and `hit` separate mirrors how bioinformatics outputs actually arrive—one FASTA length table paired with one BLAST, PAF, or MUMmer link table. You can add a second ribbon layer from a completely different comparison tool onto the same plot without reshaping or joining data frames.

## Read multiple ribbons across three sequences {#multi-span}

Most real comparisons involve three or more molecules connected by matches of very different lengths. Here **A** (`120 bp`), **B** (`90 bp`), and **C** (`60 bp`) share three unequal links: a wide `31 bp` match between A and B (`A 15–45` ↔ `B 50–80`), a narrower `16 bp` match between A and C (`A 75–90` ↔ `C 10–25`), and a `21 bp` match on B matched to a `16 bp` interval on C (`B 20–40` ↔ `C 35–50`).

{{example:chord-multi-span}}

This small example introduces three practical habits used throughout the rest of this chapter:

- **Draw ribbons *before* backbones:** In `ggplot2` and `ggchord`, layers paint strictly in the order you add them. Placing `geom_link_ribbon()` before `geom_seq_arrow()` ensures that the solid sequence rulers and arrowheads sit crisply on top of the ribbon edges rather than getting washed out behind filled bands.
- **Use translucency (`alpha = 0.55`) in the interior:** Chord ribbons inevitably cross each other when three or more genomes share pairwise hits. Setting `alpha` between `0.4` and `0.6` lets crossing bands stay legible so you can trace both matches all the way from edge to edge instead of losing the lower band under an opaque fill.
- **Encode sequence identity consistently with colour:** Mapping `colour = seq_id` on `geom_seq_arrow()` gives each reference a distinct visual identity around the ring. When a sequence is already labelled directly along its arc, hiding the redundant colour legend with `scale_colour_sequence(guide = "none")` frees extra canvas area for the circle itself.

Check the `B -> C` ribbon carefully: its `B` edge spans `21` bases (`20..40`) while its `C` edge spans `16` bases (`35..50`). Notice how the band tapers smoothly toward C. In real genome alignments, asymmetric ribbon widths immediately alert you to small internal insertions or deletions between homologous blocks.

## Overlay stranded gene arrows on the same frame {#features}

Finally, add a third independent table—`genes`—holding two coding intervals: a plus-strand gene at `A 60–75 bp` (`+`) and a minus-strand gene at `B 12–20 bp` (`-`). `geom_gene()` reads only `genes`, shares the exact same coordinate ticks as `reference` and `hit`, and draws directional arrows whose tips follow each gene's recorded biological `strand`.

{{example:first-features}}

Compare the two types of arrows now visible in the same plot:

- On **A**, the gene arrow (`60–75 bp`, `strand = "+"`) points in the same direction as A's backbone arrow because both move toward higher base numbers.
- On **B**, the gene arrow (`12–20 bp`, `strand = "-"`) points *opposite* to B's backbone arrow because the gene is transcribed on the reverse strand while B's coordinate scale still increases from `1` to `80`.

Notice what did **not** happen when you added `geom_gene()`: you did not add empty `NA` rows to `genes` for sequence C, you did not duplicate `reference`, and you did not alter `hit`. Every layer owns only its own observations, validates its coordinates against the shared registered reference domain, and projects onto the exact same circular geometry.

## Common beginner pitfalls and quick checks {#adapt}

Before moving on to custom ordering, geometry, tracks, and labels, keep these four sanity checks in mind whenever a chord plot looks unexpected:

- **Duplicate or missing `seq_id` values:** Every row in `reference` must have a unique, non-empty character `seq_id` (keep version suffixes like `.1` intact—never strip them casually, as downstream links and annotations match verbatim). Any link or gene referencing an unknown `seq_id` is rejected explicitly instead of being silently dropped.
- **Coordinates outside `1..L`:** If a gene or link reports `end = 105` on a `100 bp` reference, double-check that you passed the true full length of the molecule rather than a subset or trimmed length.
- **Unit mismatch:** All sequence coordinates in a single chord plot share one unit (`bp` by default, or `aa` for protein chords). Never mix nucleotide lengths (`1500 bp`) with amino acid positions (`500 aa`) on the same axis without explicitly projecting one into the other.
- **Reading proportions versus raw lengths:** A `20 bp` ribbon occupies twice as much angular arc on a `60 bp` sequence as it does on a `120 bp` sequence. Whenever comparing absolute span widths across unequal molecules, always read the endpoint tick labels on each arc rather than relying on visual arc angles alone.

## Quick reference for core Chord building blocks {#summary}

Keep this table handy as you move into layout, curvature, tracks, and high-density bundling:

| Component | Primary role in a chord diagram | Key detail to verify |
| --- | --- | --- |
| `ggchord(reference, aes(...))` | Registers complete reference domain (`1..L`) | Pass true full molecule lengths; keep unique `seq_id` strings with version suffixes |
| `geom_seq_arrow()` / `geom_seq()` | Draws curved reference rulers | Arrowhead shows *display* direction, independent of gene strand |
| `geom_link_ribbon()` | Connects two homologous intervals across the interior | Ascending `start <= end` on both sides; draw before backbones with `alpha = 0.4–0.6` |
| `geom_gene()` / `geom_feature()` | Places coding or regulatory intervals along arcs | Uses independent tables; biological `strand` controls arrowhead tip |
| `geom_seq_label()` | Labels each sequence arc | Pair with `coord_chord(fit = "labels")` so exterior text is never clipped |
| `coord_chord()` | Projects rulers onto the shared circle | Controls `start_angle`, `direction`, per-sequence `radius`, signed `curvature`, `fit`, and `clip` |
