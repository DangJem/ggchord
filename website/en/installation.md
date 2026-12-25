This chapter installs `ggchord` and builds your first complete sequence comparison figure from scratch. Instead of asking you to memorize dozens of functions or load complex bioinformatics files upfront, we start with two tiny hand-written tables where every single number can be checked by eye against the rendered pixels. By the end of this page, you will understand the four-part layered grammar shared by every `ggchord` plot, know when to use canonical S3 tables versus plain `data.frame` objects with explicit `aes()`, switch the exact same dataset across four coordinate systems by changing one line, and export a publication-ready PDF at true physical millimetres.

<a id="requirements"></a>

## Install the development package {#requirements}

This textbook documents the `v0.50.0-beta.2` development codebase. Make sure your environment has R 4.1.0 or newer and `ggplot2` 4.0.0 or newer before installing. Because `v0.50.0` is an intentional full API overhaul that does not keep compatibility shims for `v0.29.0` or earlier, always match the code examples on this site with the same development source revision.

When reading the published website, the command below installs the exact GitHub commit that generated every figure and console output. When reading a local preview, start R in the checkout directory containing `DESCRIPTION` so that `remotes::install_local(".")` installs directly from your working tree.

<!-- ggchord:install -->

```{.r}
stopifnot(file.exists("DESCRIPTION"))
install.packages("remotes")
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
```

After installation finishes, restart your R session so no older namespace remains loaded in memory, then run the verification block below. Multiple development snapshots on the `v0.50.0-beta.2` branch share the numeric `DESCRIPTION` version `0.49.9002` (R requires numeric version components that sort before `0.50.0`). Checking the package version together with `validate_ggchord_data()` confirms that your session has loaded the current build and recognizes the canonical two-end interval link columns (`seq_id` / `seq_id2`, `start` / `start2`, `end` / `end2`). If any line stops with an error, reinstall with the command above and restart R again.

<!-- ggchord:check-install -->

```{.r}
stopifnot(packageVersion("ggchord") == "0.49.9002")
probe <- data.frame(
  seq_id = "A", start = 20, end = 40,
  seq_id2 = "B", start2 = 30, end2 = 50
)
stopifnot(ggchord::validate_ggchord_data(probe, role = "interval_link")$valid)
```

The core package runs purely in R and only depends on lightweight CRAN packages (`ggplot2`, `grid`, `grDevices`, `rlang`, `scales`, `S7`, `stats`, and `utils`). Your first plots only need `library(ggchord)`. In real-data chapters later in this guide, we use `library(dplyr)` together with the native R pipe `|>` to filter genes, select alignments, or summarize windows cleanly; if R reports that `dplyr` is missing, run `install.packages("dplyr")` once. Every complete example lists all packages it requires at the top, and optional file readers such as Biopython or `show-coords` are only needed when importing specific external formats like GenBank or MUMmer delta files.

<a id="first-plot"></a>
<a id="example-first-plot"></a>
<a id="layers"></a>

## Build your first figure in four building blocks {#layers}

Let us draw a comparison between two short example sequences: **A** (`100 bp`) and **B** (`80 bp`), joined by a single aligned interval connecting bases `20–40` on A to bases `30–50` on B. Copy the entire script into a fresh R session and run it.

{{example:start-comparison}}

Every `ggchord` plot—whether it shows two tiny synthetic fragments or four complete phage genomes with quantitative tracks and gene labels—is assembled from the exact same four building blocks:

1. **Register the reference coordinate domain (`ggchord(reference, aes(...))`)** — declares which sequences exist (`seq_id`) and how long each complete molecule is (`length`). Crucially, `ggchord()` does not draw anything by itself; it establishes the coordinate space (`1..100` for A and `1..80` for B) against which every subsequent layer will be validated and projected. Passing true full lengths here is what keeps every downstream proportion honest.
2. **Draw the sequence backbones (`geom_seq_arrow()` and `geom_seq_label()`)** — converts the registered reference domain into visible directional rulers with automatic coordinate ticks and attaches each sequence name. Notice that the arrowhead at the end of a backbone represents the *display direction* of that ruler (increasing from base `1` toward `L`), which is conceptually separate from the biological strand (`+` or `-`) of any gene arrow drawn on it.
3. **Add an independent observation layer (`geom_link_ribbon(..., data = hit)`)** — reads the pairwise interval table on its own. Unlike plotting tools that force you to merge sequences, genes, alignments, and signals into one fragile mega-table, `ggchord` keeps each observation type in its own tidy data frame. Here `hit` knows nothing about `length`, and `reference` knows nothing about the match; they meet cleanly through the shared `seq_id` identifiers.
4. **Choose a coordinate projection (`coord_chord()`)** — determines how those rulers are laid out on the page. `coord_chord()` bends A and B onto a shared circle and routes the connecting ribbon smoothly across the interior space.

Take a moment to verify the numbers in the script directly against the figure:

- **Arc lengths match true molecule sizes:** Because `100` is 25% longer than `80`, sequence A spans a visibly longer arc than sequence B. You can double-check position `40` on both ticks: it sits exactly halfway along B (`40 / 80`) and two-fifths of the way along A (`40 / 100`).
- **Intervals are one-based and closed on both ends:** In bioinformatics, a sequence of length `L` has residue positions `1, 2, ..., L`. Under one-based closed coordinates, `20..40` includes both base `20` and base `40`, covering `40 - 20 + 1 = 21` bases on A. Likewise, `30..50` covers `50 - 30 + 1 = 21` bases on B. Because both endpoints span the exact same number of bases, the two ends of the ribbon meet their backbones with equal width.
- **No silent endpoint reordering:** Always store intervals in ascending order (`start <= end`, `start2 <= end2`). Reverse-strand orientation is recorded separately in `strand` and `strand2` (`"+"` or `"-"`), never encoded by writing `start > end`.

To see how tightly the rendered geometry obeys your data, change only one number in `hit`—set `end = 50` instead of `40`—and rerun the script:

{{example:start-asymmetric}}

On the A backbone, the ribbon edge immediately stretches from `40` to `50` (`31` bases wide), while the B end remains anchored tightly at `30–50` (`21` bases wide). The smooth ribbon body tapers naturally from the wider match end to the narrower one without distorting either tick scale.

## Understand canonical S3 tables versus explicit `aes()` {#table-styles}

When reading examples across this textbook, you will encounter two equally valid ways to supply data to `ggchord()` and its layers. Understanding why both exist will prevent almost every beginner mapping error.

The two panels below draw the exact same comparison using the two styles side by side:

{{example:start-canonical-vs-plain}}

On the **left**, the tables are created with `as_ggchord_seq()` and `as_ggchord_link()`. These preparation helpers—just like all file readers such as `read_fasta_lengths()`, `read_gff3()`, `read_blast()`, and `read_paf()`—validate coordinates, normalize reversed alignment endpoints into ascending order while preserving `strand` / `strand2`, and attach a canonical S3 class (such as `ggchord_seq_df`, `ggchord_feature_df`, `ggchord_link_df`, or `ggchord_alignment`). Because the object carries an explicit, verified schema, layers automatically recognize its structural roles (`seq_id`, `length`, `start`, `end`, `seq_id2`, `start2`, `end2`) so you do not have to repeat boilerplate `aes(seq_id = seq_id, ...)` on every layer. You only write `aes()` when mapping visual aesthetics such as `fill = identity_pct` or `colour = strand`.

On the **right**, the inputs are ordinary plain `data.frame` objects with arbitrary user column names (`contig`, `size`, `q`, `q1`, `q2`, `s`, `s1`, `s2`). Because `ggchord` **refuses to silently guess column names** on untyped data frames—a table in bioinformatics often contains ambiguous pairs like `start` / `qstart` / `sstart`—you map every required structural role explicitly inside `aes()`. If a required role is missing or misspelled, `ggchord` stops immediately with a clear message telling you which role needs mapping.

As a rule of thumb: when working with real files or `as_ggchord_*()` helpers, let canonical S3 classes keep your code concise; when prototyping quick tables or working with arbitrary data frames from other R packages, write explicit `aes()` mappings directly (or convert once with `as_ggchord_*()` and its `columns` argument).

## Switch coordinate systems without changing your data {#compare-views}

In many visualization scripts, switching from a circular chord plot to a linear synteny figure forces you to throw away your plotting code and rewrite everything from scratch for a different library. In `ggchord`, **data layers and coordinate projections are completely decoupled**.

In the example below, `base` defines the exact same `reference` table, backbone arrows, and `21 bp` link layer once. Adding a different `coord_*()` line projects that exact same biological evidence onto four fundamentally different layouts. (Note that `ggchord_fusion()` and `layout_fusion_grid()` are only used here to display all four outputs side by side in a single illustration; in everyday analysis you simply write `base + coord_collinear()` or whichever single projection answers your question.)

{{example:guide-four-views}}

Choosing the right coordinate system matters more than tweaking colours or fonts. Compare the four multi-sequence projections below:

| Coordinate system | Geometric layout | Key strength | Best suited for |
| --- | --- | --- | --- |
| `coord_chord()` | Sequences arranged as arcs around a shared circle | Compact global symmetry; all pairs share one interior space | All-by-all genome overview, macro-synteny, and full-length proportions |
| `coord_collinear()` | Parallel horizontal rows or vertical columns | Straight rulers make linear order and inversions effortless to read | Gene order, rearrangements, homologous anchor alignment, and multi-track browsers |
| `coord_spokes()` | Straight rulers radiating outward from a central hub | Combines linear tick precision with wide angular wedges | Comparing one focal genome against several partner lineages |
| `coord_sankey()` | Mirrored query and subject banks facing each other | Separates outgoing (query) from incoming (subject) roles cleanly | Directional query → subject flows and span-width comparisons |

Even when you switch between curved arcs and straight parallel rows, every ribbon edge stays locked to `A 20–40 bp` and `B 30–50 bp`. None of the coordinate systems alter your data tables or rewrite sequence numbering.

<a id="layouts"></a>

## Export figures at true physical print dimensions {#layouts}

A `ggchord` figure lives simultaneously in **two distinct unit systems**: along any sequence path, coordinates are measured in biological units (`bp` for DNA/RNA or `aa` for proteins); perpendicular to the sequence path, backbone thickness, arrow heights, lane clearances, track bands, and label margins are solved in **physical millimetres (`mm`)**.

This design eliminates the most frustrating failure mode in scientific plotting—a figure that looks spacious on a wide laptop monitor, only to collapse into overlapping text when scaled down to an `85 mm` single-column or `180 mm` double-column journal figure. Because the layout engine measures text boxes and offsets against the exact output device dimensions, always export with explicit physical size arguments:

```{.r}
library(ggplot2)
ggsave("first-comparison.pdf", plot = comparison, width = 160, height = 110, units = "mm")
```

Run `getwd()` in R to verify where `first-comparison.pdf` was written. When fine-tuning dense labels on complex figures, inspect the layout at the exact target publication size before saving using `view_ggchord(comparison, width = 160, height = 110, units = "mm")`—that renders the figure inside an isolated preview matching your final paper dimensions rather than whatever size your interactive plot pane happens to be. For raster outputs (`png`), choose physical `width` and `height` to control text legibility, and adjust `dpi` (typically `300` for publication) solely to control pixel sharpness.

## Navigate the eight view chapters {#choose}

Each remaining chapter in **Plotting guide** is a self-contained, deeply worked textbook dedicated to one coordinate system (or multi-view `Fusion` composition). Lessons progress step by step from minimal coordinate verification through individual geometric controls, annotations, labels, quantitative tracks, and real-data workflows up to a complete publication flagship figure:

| Chapter | View family | Scope covered in depth |
| --- | --- | --- |
| [3.2 Chord diagrams](chord.md) | `coord_chord()` | Proportion arcs, rotation, mixed radii and signed curvature, axes, windows, ribbons, gene lanes, labels, tracks, scoped scales, bundling, groups, and real-file workflows |
| [3.3 Collinear plots](collinear.md) | `coord_collinear()` | Parallel rows, orientation flips, landmark anchoring, gene clusters, cross-row routing, quantitative tracks, clade groups, and antiparallel DNA duplex pairs |
| [3.4 Spokes plots](radial-synteny.md) | `coord_spokes()` | Radiating rulers, hub clearance, spoke curvature, gene labels, non-adjacent link routing, clade sectors, and spoke-mounted tracks |
| [3.5 Sankey views](sankey.md) | `coord_sankey()` | Mirrored query/subject banks, horizontal flow, curved banks, directional tips, gradient ribbons, bundling, and per-bank instance layers |
| [3.6 Circular maps](circular.md) | `coord_circular()` | Single-molecule plasmid maps, split-origin features, primers and staggered cuts, crowded labels, circular quantitative tracks, and concentric multi-ring comparisons |
| [3.7 Alignment dot plots](dotplot.md) | `coord_dotplot()` | Structural-variant slopes, inversion vs axis flip, HSP filtering, k-mer tuning, all-by-all matrices, binned density clouds, and marginal tracks |
| [3.8 Sequence grids](grid-guide.md) | `coord_grid()` | Unaligned and aligned character grids, wrapping, column/source overlays, cuts, arcs, protein reference dot-diffs, column statistics, and sequence logos |
| [3.9 Fusion composition](fusion.md) | `ggchord_fusion()` | Grid and `design` layouts, custom rectangles, shared scales and guides, cross-panel links, automatic/manual magnification, and zooming to real bases |

Every chapter uses concise, standalone examples so you can copy any block into R, tweak one argument, and immediately see the geometric consequence. Begin with [3.2 Chord diagrams](chord.md) to build full mastery of `coord_chord()` from first principles.
