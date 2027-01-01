Plasmids, bacterial chromosomes, mitochondrial genomes, and many circular bacteriophages possess **no physical ends**: base `L` bonds covalently straight back to base `1`. Linear rows and straight spokes artificially cut that ring open, forcing readers to mentally stitch the right end back onto the left. **`coord_circular()`** closes a single molecule seamlessly into a continuous `360°` ring—or stacks related circular molecules onto concentric rings (`rings = "groups"` or `"sequences"`, covered in `3.6.9`)—while preserving genuine `1..L` coordinates and wrapping features smoothly across the origin at 12 o'clock.

## Draw and close a circular backbone {#draw}

Every circular map begins with the same two core columns used throughout `ggchord`: `seq_id` and `length`. Passing the table through `as_ggchord_seq(..., topology = "circular")` records circular topology explicitly so downstream sequence validators, restriction-site scanners (`find_restriction_sites()`), and primer matchers (`find_primer_bindings()`) respect origin wrap-around automatically—though `coord_circular()` also closes a plain two-column `data.frame` cleanly. By default, base **`1`** sits at **12 o'clock** (`start_angle = 0`) and tick positions advance **`direction = "clockwise"`** around the circle.

{{example:puc-backbone}}

Notice right away how clean the origin closure looks: there is no awkward vertical gap separating `L` from `1`, and `coord_circular()` keeps radial geometry strictly circular regardless of whether you save a square PNG or a wide PDF.

## Stack overlapping features without altering coordinates {#adapt}

Real plasmids pack promoters, operators, resistance cassettes, and coding sequences tightly onto overlapping spans. Add two overlapping genes on ring `R`: a plus-strand arrow from `12–40 bp` and a minus-strand arrow from `32–55 bp`. Calling **`position_lanes()`** packs both features automatically onto concentric lanes inside the ring while keeping their overlapping coordinates (`32–40 bp`) strictly aligned along the same radial angle:

{{example:first-circular}}

Read three foundational geometric invariants directly off this minimal plasmid:

1. **Lane packing adjusts only radius in millimetres:** Neither arrow's start nor end coordinate shifts—`32..40 bp` stays aligned radially straight through both concentric arcs so readers spot transcriptional overlaps immediately.
2. **Strand polarity curves naturally along the ring:** Plus-strand (`+`) arrows sweep clockwise along increasing `1 → L` coordinates, whereas minus-strand (`-`) arrows sweep counterclockwise (`end → start`).
3. **Origin closure preserves linear tick math:** Along a constant-radius circle, equal base-pair lengths always subtend equal central angles—unlike linear-plus-radial chord projections where uneven arcs complicate quick visual estimation.

## Graduate to a styled plasmid diagram {#styled}

Three lightweight layers transform a minimal ring into a clean, publication-ready plasmid map: **`geom_seq(shape = "double", thickness = 1.6)`** draws classic double-stranded DNA rails; **`geom_seq_label_circle_center()`** centres the molecule name and total length neatly inside the empty ring; **`geom_feature_label(layer = "feats", label_layout = label_layout_repel(region = "outside", offset = 5))`** attaches clean horizontal dashed elbow callouts outward around the perimeter; and **`theme_ggchord_plasmid()`** sets a crisp, quiet white paper canvas tuned specifically for circular vectors:

{{example:circular-intro-styled}}

Look closely at the calm visual polish in `pMini` (`2,400 bp`):

- **Outer labels stay balanced on both hemispheres:** `ori` lands cleanly in the upper-right quadrant, `ampR` in the lower-right, `prom` in the lower-left, and `lacZ` straight left—all connected by delicate dashed horizontal elbows crossing the double-strand rail neatly back to each inner curved feature bar!
- **Feature type legend sits unobtrusively below:** Putting `Marker`, `Origin`, `Promoter`, and `Resistance` along one horizontal bottom strip frees maximum circular radius for the plasmid ring itself.
- **Slight `radius = 0.86` leaves outer callout room:** Shrinking `radius` gently inside `coord_circular(radius = 0.86, fit = "labels", clip = "off")` gives all four perimeter labels comfortable breathing room inside a square canvas without trimming leader lines.

## Core single-ring controls at a glance {#single-ring-controls}

| Control | Function | Default / options | Purpose on a plasmid ring |
| --- | --- | --- | --- |
| `start_angle` | `coord_circular()` | Degrees CCW from 12 o'clock (`0`) | Rotates base `1` around the ring |
| `direction` | `coord_circular()` | `"clockwise"` / `"counterclockwise"` | Sets increasing tick direction |
| `radius` | `coord_circular()` | Scalar in `(0, 1]` (e.g., `0.86`) | Reserves perimeter whitespace for outer callouts |
| `rings` | `coord_circular()` | `"single"`, `"groups"`, `"sequences"` | Single plasmid vs. concentric multi-ring series |
| `fit`, `clip` | `coord_circular()` | `"geometry"` / `"labels"`, `"on"` / `"off"` | Expands margins cleanly for outer perimeter text |
| `shape`, `thickness` | `geom_seq()` | `"line"`, `"band"`, `"double"` / `mm` | Double-stranded rails vs. slim single ring |
| `region`, `offset` | `label_layout_repel()` | `"outside"`, `"inside"`, `"on_feature"` / `mm` | Places callouts cleanly around dense plasmids |
| `theme_ggchord_plasmid()` | Theme | Preset | Clean publication styling tuned for plasmid figures |

## Choosing single-ring `coord_circular()` vs. other `ggchord` views {#view-choice}

| Scientific goal | Best coordinate system | Why it wins |
| --- | --- | --- |
| One closed plasmid, chromosome, or organelle (`L → 1`) | `coord_circular(rings = "single")` | Preserves true physical closure and wraps origin features |
| `2–4` related plasmids sharing functional cassettes | `coord_circular(rings = "groups")` | Concentric rings keep homologous cassettes radially aligned |
| Linear operon order or exon–intron gene models | `coord_collinear()` | Stacked horizontal rows simplify strict left-to-right scanning |
| Dense all-against-all links across `4–12` genomes | `coord_chord()` | Open shared interior avoids nested concentric gaps |

## Four checks before leaving your first plasmid map {#first-checks}

1. **Mark `topology = "circular"` explicitly when scanning DNA:** `find_restriction_sites()` and `find_primer_bindings()` need circular topology (or `circular = TRUE`) so EcoRI sites or primers straddling `L → 1` are never missed!
2. **Use `feature_id` keys whenever attaching `geom_feature_label()`:** Stable keys keep every callout locked to its own coloured bar even when filtering out minor annotations.
3. **Never fake origin-spanning features with `start = 1, end = L`:** Use the **`segments`** list-column covered in `3.6.4` so a `19 bp` promoter crossing `L → 1` never paints over the entire plasmid!
4. **Always close with `fit = "labels", clip = "off"`:** Horizontal elbow labels extending beyond 3 and 9 o'clock expand export margins automatically so no plasmid name slices off the PDF border.

## When to use `plasmid-catalog` alongside these lessons {#catalog-note}

Every lesson from `3.6.1` through `3.6.11` builds from minimal focused scripts up to concentric multi-ring evolution comparisons. Whenever you want to inspect complete, publication-tuned scripts for real laboratory vectors—from **`pUC19`** and **`pBR322`** to **`pETDuet-1`**, **`pcDNA3.1(+)`**, and **`Cas9`** editing backbones—open the collapsible plasmid catalogue directly inside the `3.6` sidebar navigation menu (`plasmid-catalog`).

## Diagnosing common first-ring mistakes {#first-troubleshoot}

- **Outer labels clip at 3 or 9 o'clock:** Set `radius = 0.80–0.86` and add `fit = "labels", clip = "off"` inside `coord_circular()`.
- **Two overlapping features vanish behind each other:** Pass `position = position_lanes(side = "inside")` to `geom_feature()` or `geom_gene()` so overlapping elements automatically separate into concentric lanes.
- **Ticks read backwards compared to a commercial plasmid map:** Pass `direction = "counterclockwise"` inside `coord_circular()` if your reference map runs counter-clockwise from 12 o'clock.
- **Restriction site spanning base `1` is missing:** Pass `circular = TRUE` to `find_restriction_sites()` (and `topology = "circular"` to `as_ggchord_seq()`).

## Understanding circular seam coordinates versus linear coordinates {#seam-semantics}

On a linear plasmid export in a plain text viewer, position `1` sits arbitrarily on the far left and position `L` sits on the far right—making a promoter running `5,404..5,420 → 1..2` look broken into two unrelated fragments at opposite ends of the file. Inside `coord_circular()`, `ggchord` preserves exact **1-based closed ascending integers (`1..L`)** internally while mapping base `L` right beside base `1` at the 12 o'clock seam! That separation guarantees **both geometric honesty and data portability**: every feature exported back to GFF3 or GenBank retains valid `1..L` indices, while every rendered arc wraps seamlessly around the closed physical molecule without a fake gap.

## Reading plasmid diagrams systematically as a molecular biologist {#read-plasmid}

When opening an unfamiliar laboratory vector built with `coord_circular()`, check five landmarks in order:

1. **Vector name and exact length (`geom_seq_label_circle_center()`):** Confirm total size (for example `2,686 bp` for `pUC19` or `5,420 bp` for `pETDuet-1`) before estimating insert ratios.
2. **Origin seam (`1 / L`) and rotational direction:** Check whether ticks advance clockwise (standard `ggchord` default) or counterclockwise so upstream/downstream promoter orientation reads accurately.
3. **Replication origin and antibiotic selection marker:** Locate `ori` and `AmpR`/`KanR` arrows first to orient the plasmid backbone mentally before examining the cloning insert.
4. **Strand polarity of coding frames versus regulatory elements:** Verify clockwise (`+`) versus counterclockwise (`-`) arrows align cleanly along their concentric lanes without relying solely on colour.
5. **Cloning sites and primer arrows (`3.6.5`):** Confirm whether unique restriction cuts (`EcoRI`, `BamHI`, `HindIII`) and sequencing primers (`M13 fwd` / `M13 rev`) sit cleanly around the multiple cloning site!

## Building a minimal reusable plasmid template for your lab {#lab-template}

When annotating dozens of engineered constructs from the same cloning series, separate **raw vector data** (GenBank/FASTA files read via `read_fasta_lengths(..., keep_sequence = TRUE)` or `read_genbank()`) from a concise plotting helper storing your shared palette (`Origin`, `Resistance`, `Marker`, `Promoter`), double-strand rail thickness (`1.4–1.6 mm`), and `theme_ggchord_plasmid()`. Every new construct updates consistently in seconds without repeating fragile copy-paste layout tweaks.
