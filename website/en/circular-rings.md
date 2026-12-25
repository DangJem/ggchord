When comparing related plasmids, viral genomes, or organelle replicons, stacking them onto **concentric circular rings** keeps homologous cassettes radially aligned across crisp inter-ring corridors. Inside `ggchord`, **`coord_circular(rings = "groups")`** (or `"sequences"`) pairs with **`layout_ring()`** to control every ring's radius, inter-ring gap, `start_angle`, and `angular_gap` independently—while enforcing honest **physical millimetre clearance** so rings never quietly crush into each other!

## Allocate sequence groups onto concentric rings {#allocate}

Pass `rings = "groups"` inside `coord_circular()` to map each group defined by `seq_groups()` onto its own concentric circle (or pass `rings = "sequences"` for one sequence per ring). Here **Outer** (`A1`, `A2`) and **Inner** (`B1`, `B2`) sit on concentric rings at `radius = 1.0` and `0.56`, while `scale_for(..., tracks = "signal", by = "ring")` trains **separate Y axes per ring**:

{{example:circular-multi-ring}}

Notice how cleanly `by = "ring"` protects dynamic range: the inner ring's large signal (`10–28`) never flattens the outer ring's smaller signal (`2–7`) into a flat line!

## Three rings, adjacent corridors, and crossing policies {#three-rings}

When ribbons span three or more concentric circles under **`route = "radial"`**, `ggchord` inspects every ribbon automatically for **intermediate-ring crossings**:

- **`crossing = "auto"` (default):** Draws the ribbon and prints a concise warning summary naming every crossed ring.
- **`crossing = "error"`:** Halts loudly if *any* link cuts across an intermediate ring—ideal when building publication-grade adjacent-ring comparisons!
- **`crossing = "allow"`:** Draws crossing ribbons silently without warning.

Restricting links strictly to adjacent corridors (`Inner → Middle` and `Middle → Outer`) passes `crossing = "error"` cleanly and frames a calm center for `geom_seq_label_circle_center()`:

{{example:circular-three-rings}}

## Open aligned 12 o'clock header gaps with `angular_gap` {#header-gap}

Real multi-ring plasmid evolution figures (`case-circular-rings.R`) need room to stack ring titles (`pcDNA3.1(+)`, `pBluescript II`, `pUC19`) neatly without sitting on top of closed DNA rails or crossing ribbons. Inside `layout_ring()`, pairing **`angular_gap`** (degrees of open wedge) with **`start_angle = -angular_gap / 2`** centers a crisp aligned gap straight at 12 o'clock across every ring simultaneously:

{{example:circular-ring-gap-header}}

Look at the geometric precision inside this two-ring comparison: the **outer ring** uses `angular_gap = 18, start_angle = -9`, while the **smaller inner ring** uses a slightly wider `angular_gap = 26, start_angle = -13` so both openings measure nearly identical *physical millimetre width* at 12 o'clock! Simultaneously, notice the **twisted terracotta bowtie ribbon** on the left encoding the inverted cassette (`strand2 = "-"`), clearly distinct from the smooth teal direct match on the right!

## Exact `layout_ring()` control reference {#ring-table}

| Argument | Function | Unit / options | Purpose |
| --- | --- | --- | --- |
| `rings` | `coord_circular()` | `"single"`, `"groups"`, `"sequences"` | Selects single vs. multi-ring allocation mode |
| `id` | `layout_ring()` | Exact group name or `seq_id` | Targets one concentric ring |
| `radius` | `layout_ring()` | Numeric in `(0, 1]` | Relative radius (outside-to-inside order) |
| `gap` | `layout_ring()` | Physical `mm` | Minimum clearance below ring (not allowed on innermost ring!) |
| `start_angle` | `layout_ring()` | Degrees CCW from 12 o'clock | Rotates individual ring independently |
| `angular_gap` | `layout_ring()` | Degrees | Opens clean header/seam gap on that ring |
| `crossing` | `geom_link_ribbon()` | `"auto"`, `"error"`, `"allow"` | Policy for links crossing intermediate rings |

## Watch the #1 multi-ring ordering gotcha {#ordering-gotcha}

**Always set `layout_sequences(order = c("Outer", "Middle", "Inner"))` (or `seq_groups(order = ...)`) explicitly when using `rings = "sequences"` or `"groups"`!** Without an explicit `order`, `ggchord` sorts ring names **alphabetically**—putting `"Inner"` *outside* `"Outer"` (`r = 1.0`) and triggering confusing radial-clearance errors! Declaring explicit outside-to-inside order eliminates that bug permanently.

## Diagnosing multi-ring clearance and crossing errors {#rings-troubleshoot}

- **Error `Ring 'Inner' (r=1) and 'Outer' (r=1) cannot fit required radial clearance`:** Add **`layout_sequences(order = c("Outer", "Inner"))`** so `"Outer"` actually sits on the outside ring!
- **Error `Innermost ring has no following gap`:** Remove `gap = ...` from the innermost `layout_ring()` call.
- **Error `cannot fit required radial clearance of X mm`:** Widen your `ggsave()` canvas (`width = 9, height = 9` or `12 × 12 in`), shrink inner ring `radius`, or reduce `thickness`/`gap` on attached tracks.
- **Unexpected warning about crossing an intermediate ring:** Reorder rings so strongly linked pairs sit adjacent, or set `crossing = "allow"` intentionally when documenting long-range jumps.

## Choosing `rings = "groups"` versus `rings = "sequences"` {#groups-vs-seqs}

Both multi-ring modes share identical `layout_ring()` mechanics yet model different dataset shapes:

- **`rings = "sequences"`:** Assigns **exactly one complete molecule per concentric ring** (shortest to write when comparing `2–4` single plasmids like `Outer`, `Middle`, `Inner` in `circular-ring-scoped-tracks`). Remember to declare `layout_sequences(order = c("Outer", "Middle", "Inner"))` explicitly so alphabetical sorting never flips `"Inner"` outside `"Outer"`!
- **`rings = "groups"`:** Maps **each group defined by `layout_sequences(group_by = seq_groups(by = ..., order = ...))` onto one concentric ring**—essential when **multiple scaffolds, contigs, or fragmented chromosomes** must share one ring (as in `circular-multi-ring`, where `A1` + `A2` share `"Outer"` and `B1` + `B2` share `"Inner"`!).

## Keeping physical `angular_gap` widths visually aligned across radii {#angular-math}

Remember basic arc geometry whenever stacking aligned 12 o'clock title gaps across three concentric rings: **arc length equals radius × angle (`s = r × θ`)**. A `14°` opening on an outer ring (`r = 1.0`) looks twice as wide in millimetres as a `14°` opening on an inner ring (`r = 0.5`)! Scaling inner `angular_gap` proportionally (`outer = 18°`, `inner = 26–32°`) and pairing each with `start_angle = -angular_gap / 2` aligns every ring seam into a crisp symmetrical vertical header slot straight down 12 o'clock—exactly the visual signature seen in `circular-ring-gap-header` and `case-circular-rings.R`!

## Comparing `crossing = "error"`, `"auto"`, and `"allow"` responsibly {#crossing-discipline}

Whenever building a three- or four-ring comparison for publication, start with **`crossing = "error"`**! Keeping links strictly inside adjacent corridors (`Inner ↔ Middle`, `Middle ↔ Outer`) prevents confusing crisscrossing spaghetti straight over intermediate DNA rings. Only switch to `"auto"` or `"allow"` when documenting a genuine **skip-ring homology event** (for instance, an ancestral cassette lost in the middle plasmid yet retained in both inner and outer vectors)—and colour that skip-ring ribbon distinctly with low `alpha` so readers distinguish it immediately from adjacent-ring synteny!

## How many concentric rings remain readable in practice? {#ring-limit}

On a standard `10–12 in` square PDF, **`2` to `4` concentric rings** represent the readable golden zone—each corridor spans `18–30 mm`, plenty of room for twisted inversions and two-sided cassette bars. Beyond `5` rings, inner circumferences shrink rapidly below legible radii; switch to `coord_collinear()` (parallel horizontal rows) or `coord_chord()` (single shared outer ring) instead!

## Rotating individual rings with `start_angle` to align homologous cassettes straight radially {#ring-align-rotation}

In real plasmid evolution studies, two related vectors rarely share the exact same GenBank base-`1` coordinate origin—meaning an `AmpR` cassette sitting at 3 o'clock on `pUC19` might sit at 9 o'clock on `pcDNA3.1(+)`, forcing ugly diagonal ribbons straight through the inner corridor! Passing a tailored **`start_angle`** inside each individual `layout_ring()` rotates that ring independently until conserved cassettes (`ori`, `AmpR`, `lacZα`) stack straight **radially one above another**, eliminating needless twists while keeping every single tick number 100% faithful to each plasmid's original GenBank file!

## Inspecting real-world multi-ring gaps with `layout_ring(gap = ...)` {#gap-behaviour}

When you omit explicit `radius` on an inner ring and supply **`gap = 6`** (`mm`) on the outer ring, `ggchord` automatically computes the maximum safe inner radius satisfying `inside_extent + gap + outside_extent` at your export size! Remember **two explicit rules** from `R/layout-ring.R`: never set `gap` on the innermost ring (which has no ring nested beneath it), and always provide `layout_sequences(order = ...)` (or `seq_groups(order = ...)`) so outer rings really sit outside inner rings before clearance math executes!

## Combining multi-ring comparisons with `facet_wrap()` for cohort studies {#ring-facets}

If your project compares **two separate plasmid engineering lineages** side by side (say, bacterial cloning lineage vs. lentiviral expression lineage), put a `lineage` column on `seqs` or `links` and split with `facet_wrap(~lineage, ncol = 2)`. Keep outer radii consistent and export generously wide (`12 × 6.5 in`) so both concentric ring families read crisply beside one shared legend!

## Understanding `length_mode`, `align`, and `anchor` inside `layout_ring()` {#ring-length-align}

Beyond `radius`, `gap`, `start_angle`, and `angular_gap`, `layout_ring()` provides `length_mode`, `align`, and `anchor` to control how rings of unequal total sequence length share visual circumference. Keeping the default scaled geometry represents plasmid size honestly at a glance, while explicit alignment anchors—such as locking a conserved resistance cassette or replication origin to the `12` o'clock axis across every ring—let readers compare insertions and deletions radially straight outward from the center without mentally rotating adjacent rings.

## Avoiding `gap` on the innermost ring during multi-ring layout setup {#innermost-no-gap}

Each `layout_ring(gap = ...)` declaration specifies the physical millimetre corridor separating that ring from the next ring *inward* toward the center. Because the innermost ring has no neighbor closer to the center, assigning `gap` to it is geometrically undefined and triggers an explicit validation error. Order your rings intentionally from outermost to innermost with `layout_sequences(order = ...)`, assign explicit `radius` bounds when exact concentric spacing matters, and attach `gap` strictly to outer and middle rings whose inward neighbor actually exists.

## How `rings = "groups"` keeps multi-contig draft plasmids coherent {#groups-multi-contig}

When comparing one finished reference plasmid against a two-contig assembly draft, placing all three sequences on separate rings via `rings = "sequences"` breaks visual symmetry and wastes an entire concentric band. Assigning both draft contigs to the same group and setting `rings = "groups"` keeps the finished reference on one full ring and seats both draft contigs cleanly along the companion ring separated by a subtle angular break. That matches the biological reality—two fragments of one replicon—while keeping inter-ring homology ribbons short and easy to follow.

## Pairing multi-ring layouts with restrained background fills and neutral backbones {#ring-contrast}

Concentric rings multiply ink density rapidly: three rings with bright thick backbones, saturated CDS arrows, and opaque inter-ring ribbons fight fiercely for attention. Let the structural rails stay quiet in light slate or dark charcoal, reserve vivid hue strictly for the focal gene families or unique cassettes you are discussing in the text, and render background homology ribbons at low opacity (`0.18–0.32`). Restraint gives multi-ring comparisons the calm legibility of a textbook diagram even when comparing three complete viral genomes.
