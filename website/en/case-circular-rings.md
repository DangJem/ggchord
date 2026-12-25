How did three iconic laboratory vectors—the minimal *E. coli* cloning backbone **`pUC19`** (`2.7 kb`, inner ring), the phagemid **`pBluescript II SK(+)`** (`3.0 kb`, middle ring), and the mammalian expression vector **`pcDNA3.1(+)`** (`5.4 kb`, outer ring)—inherit and invert core functional cassettes across generations? This flagship study traces all six conserved cassettes using `coord_circular(rings = "groups")` on `flagship_circular_example`.

{{figure:case-circular-rings}}

**Quick reading route:** Start inside the aligned 12 o'clock header gap to read all three plasmid names and sizes stacked cleanly from outside to inside. Trace each inter-ring ribbon across adjacent corridors: **`lacZα`**, **`ori`**, and **`AmpR`** run forward without inversion from `pUC19` through `pBluescript II SK(+)` into `pcDNA3.1(+)`, whereas **`f1 ori`** flips in a crisp `429 bp` twisted inversion between `pBluescript II SK(+)` and `pcDNA3.1(+)`. Around the outer perimeter, a `300 bp` GC% curve and horizontal elbow labels summarize `pcDNA3.1(+)` cleanly without crowding either interior corridor.

## 1. Extract conserved cassettes directly with `find_kmer_matches()` {#inputs}

Rather than relying on external alignment files, the script scans adjacent plasmid pairs using exact `19-mer` runs from `find_kmer_matches()` (`strand = "both"`), keeps the dominant diagonal per cassette, and classifies each link as forward synteny or inverted cassette (`f1 ori`).

{{step:case-circular-rings:source}}

## 2. Allocate concentric rings, aligned gaps, and two-sided cassettes {#rings}

`layout_sequences(group_by = seq_groups(...))` assigns the three plasmids strictly outside-to-inside, while each `layout_ring()` opens an aligned 12 o'clock gap (`start_angle = -angular_gap / 2`) for the stacked headers. Low-saturation ribbons trim back slightly via `position_offset_ends()`, and **`pBluescript II SK(+)`** places **`lacZα`** on its *inner* face (facing `pUC19`) and **`f1 ori`** on its *outer* face (facing `pcDNA3.1(+)`) so neither corridor crowds!

{{snippet:case-circular-rings:rings}}

## 3. Scope the GC% track and labels exclusively to the outer ring {#tracks-labels}

Declaring `layout_track(..., rings = "Outer")` keeps the `300 bp` sliding-window GC% track strictly around `pcDNA3.1(+)`, while repelled horizontal elbow labels occupy only the spacious outer perimeter—leaving both interior corridors calm and readable. (Note that stacked 12 o'clock ring headers use `geom_text()` inside the custom top gap; for routine single- or multi-ring plots, `geom_seq_label()` and `geom_seq_label_circle_center()` place titles automatically.)

{{snippet:case-circular-rings:tracks-labels}}

## 4. Design choices & how to adapt this figure {#adapt}

| Design element | Implementation in `case-circular-rings.R` | Why it works & how to adapt |
| --- | --- | --- |
| Aligned 12 o'clock gaps | `layout_ring(..., angular_gap = ..., start_angle = -angular_gap / 2)` | Stacks all three ring names cleanly without crossing closed rails |
| Two-sided middle ring | `lacZα` inner face; `f1 ori` outer face | Halves visual crowding inside the busiest middle plasmid |
| Scoped GC% track | `layout_track(..., rings = "Outer")` | Protects inter-ring corridors from empty repeated track axes |
| Ribbon breathing room | `position_offset_ends()` with negative `mm` offsets | Prevents ribbons from washing over cassette arrowheads |

## Complete runnable code {#complete}

Run the full script in a clean R session with `ggchord` v0.50.0-beta.2 to reproduce the complete figure shown at the top of this page.

{{example:case-circular-rings}}
