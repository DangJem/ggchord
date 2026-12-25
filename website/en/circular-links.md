Most single-ring plasmid figures show annotations around the perimeter, leaving the spacious circular interior empty save for a centered title. Yet whenever a circular chromosome, organelle genome, or engineered vector contains **internal duplicated repeats, recombination cassettes, or long-range regulatory contacts**, drawing `geom_link_ribbon()` or `geom_link_line()` directly *inside* the closed ring turns that quiet interior into a crystal-clear **single-sequence chord diagram**!

## Draw direct and inverted intra-ring repeats with `geom_link_ribbon()` {#ribbons}

When both endpoints of a ribbon live on the **same circular sequence** (`seq_id == seq_id2`), `ggchord` curves each band smoothly through the circular interior between the two true genomic intervals. Here a `2,000 bp` circular molecule carries one **direct repeat** (`150–310 bp` ↔ `1,200–1,360 bp`) and one **inverted repeat** (`950–1,110 bp` ↔ `1,620–1,780 bp`):

{{example:circular-self-ribbons}}

Read the visual contrast immediately inside this single-ring figure:

1. **Direct versus inverted repeats separate instantly:** Colouring by `repeat_type` distinguishes the teal direct repeat from the terracotta inverted repeat while keeping exact `150..310` and `1,200..1,360` contact spans aligned straight onto the double-strand backbone.
2. **Smooth interior bezier curvature avoids sharp corners:** Ribbons bend naturally toward the circle center so even nearly opposite intervals never flatten into razor-thin straight bars.
3. **Origin coordinates remain honest:** Notice the seam tick `1 / 2000` sits undisturbed at 12 o'clock, confirming full circular closure while links traverse freely across the interior.

## Connect point-to-point regulatory contacts with `geom_link_line()` {#regulatory}

For **single-base regulatory contacts**—promoter-to-enhancer loops, operator binding pairs, CRISPR spacer matches, or recombination breakpoint coordinates—replace wide ribbons with **`geom_link_line()`** carrying directed arrowheads (`grid::arrow(...)`):

{{example:circular-regulatory-arcs}}

Verify the canonical column contract for intra-ring point arcs: **map `seq_id`, `pos`, `seq_id2`, and `pos2`** (never interval columns `start`/`end`!). Adding `geom_seq_label_circle_center()` right inside the quiet hub labels the plot cleanly without obscuring a single arc curve.

## Combining internal links with perimeter annotations safely {#combine}

Whenever layering internal chords alongside CDS arrows or primers on the same plasmid ring, assign clear radial territory so neither layer steals space from the other:

| Ring zone | Best occupant | Key parameter |
| --- | --- | --- |
| Deep interior (`r < 0.85`) | Intra-ring `geom_link_ribbon()` / `geom_link_line()` | `alpha = 0.45–0.58`, drawn **first** |
| Inner ring rim | Short regulatory features or priority CDSs | `position_lanes(side = "inside")` or slim `thickness` |
| Backbone (`r = 1.0`) | `geom_seq(shape = "double", thickness = 1.5)` | Drawn **after** links so spine stays crisp |
| Exterior perimeter | `geom_feature_label()`, `geom_primer()`, `layout_track("outside")` | `coord_circular(radius = 0.78–0.84, fit = "labels")` |

Remember one critical layering rule when placing both ribbons *and* a centered title (`geom_seq_label_circle_center()`) inside the same circle: **draw links with moderate `alpha = 0.35–0.50`**, or keep links running between offset peripheral segments so dark center text stays unmistakably legible!

## Common pitfalls with single-ring internal links {#links-troubleshoot}

- **Internal ribbons wash out the double-strand backbone:** Move `geom_link_ribbon()` *before* `geom_seq()` in the `+` chain so dark rail strokes always render cleanly on top.
- **No arcs appear when calling `geom_link_line()`:** Check that `aes()` maps `pos` and `pos2` (point coordinates) rather than `start`/`end`.
- **Two thick repeats cross opaquely into mud:** Lower `alpha` to `0.42–0.52` and add a crisp thin border (`colour = "grey30", linewidth = 0.25`) so each repeat's exact boundary remains traceable.
- **Long centered title clashes with a chord sweeping straight through `12 → 6` o'clock:** Move the plasmid title to `labs(title = ...)` above the ring instead of using `geom_seq_label_circle_center()`, keeping the entire circle interior free for chords!

## Reading direct versus inverted repeat geometry honestly {#repeat-geometry}

On a single circular ring, two homologous intervals connected by **`geom_link_ribbon()`** follow simple geometric truth: **matching strand orientation (`strand == strand2`) produces an untwisted sweeping ribbon**, whereas **opposite strand orientation (`strand != strand2`) produces a twisted bowtie ribbon** passing through the circle center! Always carry reliable `strand` and `strand2` evidence straight from your repeat finder or `find_kmer_matches()` output—never leave both silently as `"+"` when a pair is actually an inverted palindromic repeat!

## Visual limits: when a single ring gets too crowded for internal chords {#chord-limit}

A single `coord_circular()` ring comfortably supports **`2` to `8` internal ribbons** or **`3` to `15` crisp `geom_link_line()` contact arcs** inside an `8 × 8 in` canvas while staying genuinely readable. Once an internal repeat table balloons past `20–30` overlapping ribbons (for example, dense bacterial transposons or IS-element networks), switch to **multi-tier filtering** (plot only repeats `>= 500 bp` or `>= 95%` identity), split into **facets** by repeat class (`facet_wrap(~repeat_type)`), or export at larger poster dimensions (`12 × 12 in`) with lower `alpha = 0.25–0.35` so core structural backbones never drown inside solid ink!

## Pairing internal chords with an outer `GC%` ring track {#chords-plus-gc}

One striking microbial-genomics pattern puts **recombination repeats *inside* the ring** (`geom_link_ribbon()`, `alpha = 0.45`), the **double-strand chromosome backbone** at `r = 1.0`, and a **slim outer `GC%` deviation bar track** (`layout_track(side = "outside", thickness = 6.5, gap = 2.5)`) circling the perimeter. Remember to shrink `coord_circular(radius = 0.72–0.78)` slightly so the outer `GC%` ring and its 12 o'clock Y axis breathe comfortably inside the square PDF margin!

## Highlighting focal arcs without hiding background contacts {#focal-arcs}

When presenting `12` chromatin or regulatory loops inside one plasmid, colour `10` background contacts in soft low-opacity slate grey (`"grey75"`, `alpha = 0.40`, `linewidth = 0.45`) and highlight the **two experimentally validated loops** in bold terracotta (`#B54F39`, `linewidth = 1.1`) with closed arrowheads. That simple editorial hierarchy guides every reader straight to the experimental discovery within half a second!

## Mapping self-alignment tables directly from `find_kmer_matches()` {#self-kmer}

You do not need an external repeat-finder binary just to preview internal duplications on a newly assembled plasmid or chloroplast genome! Call **`find_kmer_matches(seq_df, seq_df, k = 17L, strand = "both")`** and filter strictly to non-trivial off-diagonal pairs (`abs(pos - pos2) > 50` removes the trivial self-identity diagonal `pos == pos2`!). Grouping nearby diagonal runs immediately produces clean direct and inverted repeat intervals ready for `geom_link_ribbon()` inside `coord_circular()`—retaining honest `strand` and `strand2` polarity automatically!

## Comparing internal circular chords against `coord_sankey()` self-links {#circle-vs-sankey}

Both views display internal duplications faithfully without fabricating reverse copies, yet each excels at a distinct question:

- **Single-ring `coord_circular()`:** Keeps physical ring closure intact—ideal when showing **where a repeat spans relative to `ori`, `ter`, or a `12` o'clock origin seam**, especially alongside circular `GC%` tracks or priority plasmid lanes.
- **Mirrored `coord_sankey()` (`3.5.1`):** Separates outgoing (`pos1`) and incoming (`pos2`) copies across two straight parallel rulers—ideal when **comparing exact start/end tick widths side by side** on `20+` overlapping internal repeats that would tangle badly inside a single circle!

## Keeping internal link labels concise without cluttering chords {#chord-labels}

Avoid dropping text boxes directly on top of crossing interior ribbons whenever a single ring carries more than two repeats. Instead, colour links by repeat class (`"Direct repeat"` vs. `"Inverted repeat"`), place a clean horizontal legend right below the plasmid (`theme(legend.position = "bottom")`), and reserve the circular perimeter solely for named genes or landmarks flanking each duplicated cassette—keeping every visual plane uncluttered and effortless to verify!

## Choosing `location_type` and `location_type2` carefully for internal link endpoints {#link-location-types}

Both `geom_link_ribbon()` and `geom_link_line()` expose explicit `location_type` and `location_type2` parameters so you can tell ggchord whether each endpoint table represents inclusive base cells (`1..L`) or exact inter-base boundaries (`0..L`). On small plasmids with short inverted repeats or single-base contact markers, mixing interval conventions shifts ribbons by `1 bp` at the anchor—harmless at full-plasmid scale, but immediately obvious if you later zoom in with `ggchord_fusion()`. Standardizing endpoint tables once during data preparation ensures both your circular overview and zoomed verification panels point to the exact same bases.

## Keeping `geom_seq_label_circle_center()` clear of sweeping internal ribbons {#center-label-clearance}

When two distant repeats span nearly `180°` across a plasmid, a ribbon chord passes straight through the geometric center of the circle—precisely where `geom_seq_label_circle_center()` places the plasmid name and total length. You have two clean ways to keep both readable: either shorten the chord depth by routing links closer to the inner rim with higher `alpha` contrast only on the focal pair, or place a modest opaque white halo behind the center title and move secondary statistics out to the subtitle. Always inspect diametric chords at the final export aspect ratio because thin hairlines look far lighter on screen than when printed at `300 dpi`.

## Filtering self-loop noise before plotting intra-ring homology ribbons {#self-loop-filtering}

Raw self-alignment output from BLAST or k-mer scans always includes the trivial full-length diagonal (`start == start2` and `end == end2`) alongside dozens of tiny low-complexity matches inside poly-A or GC-rich linkers. Never rely on plot aesthetics alone to hide those artifacts: filter out self-diagonal rows and impose a scientifically justified minimum length or identity cutoff explicitly inside your `dplyr::filter()` pipeline before calling `ggchord()`. Keeping the filter step visible right above the plot code lets reviewers reproduce the exact repeat count shown inside the circle.

## Using `geom_link_line()` for directional promoter–terminator loops {#directional-loops}

Whereas `geom_link_ribbon()` communicates width and shared sequence span, `geom_link_line()` is ideal when your scientific claim concerns discrete point-to-point contacts such as promoter–enhancer looping, sgRNA target pairing, or primer-dimer interactions. Keep ribbon width out of the story by mapping contact strength to line colour or subtle size rather than drawing wide translucent bands that imply false base-pair coverage. On a plasmid with fewer than a dozen contacts, crisp curved arcs convey topology instantaneously while leaving the ring interior open and calm.

## Distinguishing ribbon chord direction with subtle fill colour and end rounding {#chord-direction}

When two homologous segments inside the same plasmid share an identical sequence in the same orientation (`+ / +`), the drawn `geom_link_ribbon()` connects their matching starts and matching ends smoothly without twisting across the chord center. When the second copy is inverted (`+ / -`), the ribbon naturally crosses itself into a characteristic bowtie silhouette. Encoding direct versus inverted polarity with two calm, colourblind-safe hues—rather than relying on the crossing twist alone—lets readers spot inversion pairs instantaneously even when ribbons sit behind overlapping labels or print at small single-column scale.

## Verifying internal link topology before adding plasmid tracks {#verify-links-first}

Always build and inspect internal links on a bare double-strand ring *before* layering outer `GC%` bars, dense restriction ticks, or inner feature labels on top. At that clean stage, every stray coordinate typo, flipped `start2 > end2` pair, or accidental duplicate arc jumps off the page immediately. Once the internal topology checks out visually and numerically, re-enable your outer tracks and curated annotations one layer at a time so each visual element earns its space honestly.
