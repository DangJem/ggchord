Before memorizing function names, understanding **five design principles** will make every choice in `ggchord` feel natural and predictable. None of these ideas require programming experience — they are simple rules about keeping scientific evidence faithful while giving you complete visual freedom.

## 1. Real biological coordinates stay intact {#real-coordinates}

Imagine two printed paper rulers lying on your desk. You can move the second ruler above the first, flip it upside down so it reads right to left, fold a wide ruler into wrapped lines, or view only positions 20–60 through a magnifying glass. None of those display actions changes the numbers printed on the ruler.

`ggchord` follows the exact same discipline:

- **Sequence lengths are complete.** A 100 bp sequence always owns coordinates `1..100`, even if your genes only occupy bases 20–60.
- **Intervals stay ascending and closed.** A gene spanning positions 20 through 40 always records `start = 20` and `end = 40`, whether it sits on the plus strand or the minus strand. Biological strand is recorded separately, never smuggled in by reversing start and end.
- **Interbase cuts sit between bases.** Restriction cleavage happens *between* nucleotides, so cut boundaries live on `0..L` (where `0` precedes base 1 and `1` sits between bases 1 and 2) rather than pretending a cut is a residue.
- **Display copies never duplicate sources.** Showing sequence A twice (for example, top and bottom rows in an A–B–A comparison, or left and right banks in a Sankey diagram) creates two *display instances* pointing back to one biological reference.

## 2. Independent tables, independent layers {#layer-independence}

Many genomics plotting scripts force you to merge sequences, genes, alignments, and signals into one fragile mega-table before drawing. When one column is missing or one annotation overlaps another, everything breaks together.

In `ggchord`, every kind of biological observation keeps its own ordinary data frame:

- One table states the **references** (sequence names and full lengths).
- Another table holds **features** (genes, promoters, primers, domains).
- Another holds **relationships** (BLAST hits, synteny blocks, base-pair arcs).
- Another holds **signals** (GC%, read depth, conservation scores).

Each plotting layer reads only the table it needs. You can add three separate gene layers, overlay two different alignment tracks, hide a noisy signal layer, or label only a curated subset of features — without touching or mutating any other layer's records.

## 3. Explicit mappings instead of silent guessing {#explicit-mapping}

Some tools automatically search your table for columns named `seq`, `start`, `end`, or `strand`. That feels convenient for five minutes, until a table carries both genomic coordinates and alignment coordinates, or uses custom headers like `contig`, `qstart`, and `product`. Silent guessing then plots the wrong columns without warning.

`ggchord` follows `ggplot2`'s explicit aesthetic mapping rule: every layer tells you — and tells R — exactly which column serves which structural or visual role (`seq_id`, `start`, `end`, `fill`, `colour`). Your original column names stay free, and any missing required role raises a clear, immediate message rather than drawing misleading geometry.

## 4. Geometry defines shape; coordinates define projection {#geometry-projection}

A gene arrow has a biological shape (a shaft and a pointed head), and a homology ribbon connects two intervals. Whether that arrow and ribbon appear on circular arcs, straight parallel rows, radiating spokes, mirrored columns, or concentric rings is **not** a property of the gene or the match — it is a choice of **coordinate projection**.

Separating *what you draw* (geometries) from *where it lives on the page* (coordinate systems) and *how values turn into colours or axes* (scales and themes) yields two huge benefits:

- **One mental model covers eight views.** Learning how to stack genes, style ribbons, bind labels, or scope two legends once works identically across every coordinate system.
- **Visual comparisons stay scientifically fair.** Switching from parallel rows to circular arcs changes only the projection line, guaranteeing that the underlying intervals and evidence are unchanged.

## 5. Honest physical layout and explicit diagnostics {#physical-honesty}

Scientific figures live at real physical sizes — an 85 mm single-column journal panel or a 180 mm full-page figure. A label that looks spacious on a huge monitor can collide badly when exported to PDF.

Because of this, `ggchord` separates **source units** (bp or aa along the sequence) from **physical units** (millimetres perpendicular to the sequence for track heights, lane spacing, arrow thickness, and label clearance):

- **No silent crowding or fabricated positions.** When concentric rings run out of physical radius, when a query asks for a gap cell (`pos = NA`), or when a link crosses an intermediate ring, `ggchord` reports the exact status, millimetre shortage, or warning instead of quietly overlapping or dropping observations.
- **Plotting never runs hidden bioinformatics analyses.** Drawing a figure never silently runs BLAST, translates proteins, or invents complementary strands behind your back. File reading, motif search, translation, and alignment statistics are explicit, inspectable preparation steps.

## Common pitfalls vs. the ggchord approach {#comparison}

| Common visualization pitfall | How ggchord prevents it |
| --- | --- |
| Flipping a sequence reverses its base coordinates | Display orientation flips only the projection; source coordinates remain `1..L`. |
| Encoding minus strand by writing `start > end` | Intervals stay ascending (`start <= end`); biological direction stays in `strand`. |
| Two quantitative tracks look equal height despite different scales | Track height in mm is separate from data Y limits; `scale_for()` and `track_limits()` make every domain explicit. |
| Hiding crowded labels accidentally deletes the underlying features | Feature shapes and text labels live in separate layers bound by `feature_id`, so shapes stay complete when labels are filtered. |
| Changing figure dimensions breaks alignment of text and tracks | Measuring, exporting, previewing, and saving share one physical layout engine at the target canvas size. |

Continue to [Evolution & architecture history](ggchord-history.md) to see how these principles shaped each stage of `ggchord`.
