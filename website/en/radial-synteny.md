A **spokes plot** (`coord_spokes()`) arranges every registered sequence as a straight ruler radiating outward from a central hub. Think of it as uniting the strongest property of `coord_collinear()` (linear, undistorted base-pair ticks along every molecule) with the strongest property of `coord_chord()` (equal radial prominence around a shared center with wide angular wedges separating sequence pairs). That geometric compromise shines whenever one focal genome connects to two to five partner lineages, or when a handful of phage or plasmid assemblies need balanced visual weight without bending a single ruler into an arc.

Before writing your first line, memorize one essential default difference from the chord ring: **`coord_spokes()` starts at `start_angle = 0` (12 o'clock) and advances `direction = "clockwise"`**, whereas `coord_chord()` defaults to counterclockwise progression. Everything else in `ggchord`—the S3 sequence, link, and feature tables, explicit `aes()` mappings, independent `layer_id` scopes, and `layout_sequences()` controls—behaves identically across all views.

## Connect one query spoke to two partners {#draw}

Start with three short teaching sequences radiating outward from the hub: **A** (`100 bp`), **B** (`80 bp`), and **C** (`60 bp`). Two homology matches fan out from **A** into clean, non-overlapping angular wedges: `A 20–40` ↔ `B 30–50` and `A 70–75` ↔ `C 10–15`. Because the sequence data frame carries no extra metadata beyond `seq_id` and `length`, every aesthetic and coordinate role stays transparent.

{{example:first-radial}}

Read five foundational geometric facts directly off this minimal figure before reaching for any styling argument:

1. **Spoke length stays proportional to molecule length:** Under the default `length_mode = "proportional"`, **A** radiates noticeably farther outward than **B**, and **B** farther than **C**. Because each spoke axis is straight rather than curved, tick spacing remains completely uniform from the hub (`1`) to the outer tip (`L`).
2. **Backbone arrows indicate displayed direction:** Every arrow points outward away from the central opening (`inner_radius`). When you flip a spoke later with `layout_sequences(orientation = -1)`, its arrow turns inward toward the hub while its original `1..L` tick numbers remain strictly unchanged.
3. **Ribbons inhabit separate angular wedges:** The `A`–`B` ribbon occupies the upper-right wedge, whereas the `A`–`C` ribbon occupies the left wedge. Unlike stacked horizontal rows where distant pairs must leap across intervening sequences, a three-spoke star gives every pair its own open sector.
4. **Ribbon thickness measures radial span, not sector area:** The `A 20–40` match spans `20 bp` radially on **A** and `20 bp` radially on **B**; the `A 70–75` match spans only `5 bp`. Near the outer edge of a star, the circumferential arc across a wedge is wider than near the hub, so always read start and end ticks along both rulers rather than estimating homology length from the painted area of a ribbon.
5. **The central opening prevents origin collisions:** Even without explicitly supplying `inner_radius`, `coord_spokes()` opens a default hub of `0.12` (a single scalar in `[0, 1)`). That central clearance stops the `pos = 1` ticks and backbone tails of neighbouring sequences from piling onto the same pixel.

## Scale up to three real bacteriophages {#intermediate}

Toy tables confirm geometry quickly, but real genomics figures combine variable-length accessions, coding annotations on both strands, continuous identity shading, and labels that must stay clear of arrows and ticks. The example below draws three complete viral genomes from `genome_comparison_example`: **MT108731.1** (`64,323 bp`), **MT118296.1** (`32,090 bp`), and **OQ646790.1** (`57,367 bp`). It filters CDS features to at least `1,200 bp` and BLAST hits to at least `85%` identity so the main structural ribbons remain legible.

{{example:spokes-intermediate}}

Trace every layer added beyond the minimal star, one responsibility at a time:

- **Sequence layout before projection:** `layout_sequences(order = keep, orientation = c("MT108731.1" = 1, "MT118296.1" = 1, "OQ646790.1" = -1))` locks the clockwise sequence order and flips `OQ646790.1` inward while keeping every source coordinate untouched. Passing a named vector keyed by `seq_id` ensures the flip stays bound to `OQ646790.1` even if you later reorder the star.
- **Ribbon avoidance around spoke annotations:** `geom_link_ribbon(..., avoid = "smooth")` checks where the broad yellow high-identity ribbon meets coding sequences along `MT118296.1` and carves a smooth white pocket cleanly around the red CDS arrow sitting along that spoke. Neither the homology band nor the annotated gene hides the other.
- **Independent visual scales via `scale_for()`:** Assigning `id = "hits"` to the ribbon layer and `id = "genes"` to the gene layer lets two separate `fill` scales coexist cleanly without colliding: `scale_fill_identity_pct()` shades ribbons continuously by nucleotide identity, while `scale_fill_strand()` colours CDS arrows discretely by `+`/`-` strand.
- **Tip labels with margin fitting:** `geom_seq_label(anchor = "end", label_layout = label_layout_fixed(side = "positive", offset = 8, offset_along = 6))` places accession names beyond the arrowheads, and `coord_spokes(start_angle = 30, inner_radius = 0.25, fit = "labels", clip = "off")` rotates the star cleanly while expanding canvas margins so no long accession string gets clipped at export time.

## Parameter ownership: `coord_spokes()` vs. `layout_sequences()` {#ownership}

A frequent source of frustration in older spokes scripts is passing a layout option into the coordinate call, or passing a collinear gap option into a radial star. Use the table below to keep every parameter strictly in its owning function:

| Parameter | Owning function | Unit / values | Geometric purpose |
| --- | --- | --- | --- |
| `start_angle` | `coord_spokes()` | Degrees (default `0`, 12 o'clock) | Compass bearing of the first spoke |
| `direction` | `coord_spokes()` | `"clockwise"` (default) / `"counterclockwise"` | Rotational order around the hub |
| `inner_radius` | `coord_spokes()` | Single scalar in `[0, 1)` (default `0.12`) | Central hub clearance separating `pos = 1` origins |
| `curvature` | `coord_spokes()` | Signed numeric scalar | Gently bends spokes along circular arcs |
| `fit`, `clip` | `coord_spokes()` | `"geometry"` / `"labels"`, `"on"` / `"off"` | Margin expansion for outer tip labels and tracks |
| `order`, `orientation` | `layout_sequences()` | `seq_id` vector / named `1` or `-1` | Controls spoke order and per-spoke reversal |
| `length_mode` | `layout_sequences()` | `"proportional"` / `"equal"` | Honest base scaling vs. equal radial length |
| `group_by`, `group_gap` | `layout_sequences()` | `seq_groups(...)` / degrees | Widens angular wedges separating sequence clades |
| `windows` | `layout_sequences()` | `instance_id`, `seq_id`, `start`, `end` | Crops long genomes while preserving `1..L` ticks |

Two rules here deserve bold emphasis because violating them breaks plots immediately:

- **`group_gap` belongs to `layout_sequences()`—not `coord_spokes()`:** When you organize spokes into clades with `group_by = seq_groups(...)`, specify the extra angular separation in degrees inside `layout_sequences(group_gap = ...)`.
- **`gap` and `segment_gap` are unsupported on `coord_spokes()`:** In a radial star, angular spacing around the `360°` circle is computed uniformly from the spoke count (adjusted only between clades by `group_gap`). Remove `gap` and `segment_gap` whenever switching a `coord_collinear()` script over to `coord_spokes()`.

## Choosing among `coord_spokes()`, `coord_chord()`, and `coord_collinear()` {#comparison}

Because `ggchord` separates data representation from coordinate projection, the exact same `ggchord_seq_df`, `ggchord_link_df`, and `ggchord_feature_df` tables drive every view. Switching between layouts usually means changing only the final `coord_*()` layer—and removing view-specific options like `gap`:

| Scientific question | Recommended view | Structural advantage | Key trade-off |
| --- | --- | --- | --- |
| One focal genome vs. `2–5` partner lineages with straight ticks | `coord_spokes()` | Wide angular wedges + linear base rulers | Opposite spokes (`180°` apart) need `route = "curve"` |
| Dense all-against-all links across `4–12` genomes | `coord_chord()` | Shared circular interior connects every pair evenly | Curved axes distort horizontal reading slightly |
| Strict local gene-order alignment, duplex strands, or exon models | `coord_collinear()` | Parallel horizontal rows align homologous blocks vertically | Distant row pairs cross intermediate sequences |
| Single circular replicon crossing `L → 1` | `coord_circular()` | Preserves uninterrupted physical ring closure | Weak for multi-genome side-by-side alignment |

Think carefully about spoke count before committing to a star figure. Between `3` and `6` spokes, each angular wedge spans `60°–120°`, giving both CDS arrows and outer GC% tracks generous lateral breathing room. Once a comparison reaches `8` or more genomes, wedges narrow below `45°`, curved ribbons crowd around the central hub, and either `coord_chord()` (for pairwise link density) or `coord_collinear()` (for stacked synteny blocks) communicates far more clearly.

## Step-by-step protocol for reading any spokes figure {#reading-guide}

When interpreting a published or colleague-supplied spokes plot—especially one containing real phage or bacterial genomes—walk through four disciplined checks in sequence rather than glancing only at coloured ribbons:

1. **Locate the reference bearing and spoke names:** Start at the outer tips (`anchor = "end"`) to identify every accession and note whether `start_angle` places the focal genome at 12 o'clock or tilted at `30°–45°`. Check whether clade spacing (`group_gap`) visually separates distinct lineages.
2. **Verify arrow direction on every ruler:** Trace each spoke's backbone arrowhead. An arrow pointing away from the hub means forward display (`orientation = 1`); an arrow pointing inward toward the hub means display reversal (`orientation = -1`). Confirm that ticks still read genuine `1..L` coordinates in both directions.
3. **Read interval widths from tick marks, never from wedge area:** For each key ribbon, drop straight onto the linear tick scale at both endpoints. Two `5 kb` alignments—one near `pos = 5,000` and another near `pos = 50,000`—occupy equal radial length along straight spokes even though the outer ribbon sweeps across a far wider curved arc.
4. **Trace avoidance pockets and dashed borders:** When ribbons cross near a spoke, look for smooth curved pockets carved by `avoid = "smooth"` around coding arrows and inspect whether border `linetype` encodes adjacency (`neighbour` vs. `across` spoke pairs, as used in the four-genome flagship case).

## Four common pitfalls to catch early {#checks}

- **Passing `group_gap` directly into `coord_spokes()`:** Move `group_gap` into `layout_sequences()`, where clade angular spacing is declared in degrees.
- **Carrying `gap` or `segment_gap` over from `coord_collinear()`:** Delete those collinear spacing parameters on `coord_spokes()`; control star breathing room via `inner_radius` and clade-level `group_gap`.
- **Clipping horizontal accession names at 3 or 9 o'clock:** Always close spokes plots with `coord_spokes(fit = "labels", clip = "off")` so outer tip labels expand panel margins reliably at any export aspect ratio.
- **Misjudging alignment length from visual ribbon area:** A wide arc between two outer segments looks visually larger than an equally long match tucked close to the hub. Verify exact base-pair spans on the linear rulers at both ends before reporting sizes in prose.
