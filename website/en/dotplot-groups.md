Once a dot-plot matrix compares four, six, or twelve genomes spanning multiple clades or species, uniform gaps turn the grid into an undifferentiated checkerboard. Pairing **`x_group_by` / `y_group_by = seq_groups(...)`** with source-unit **`x_group_gap` / `y_group_gap`** and outer **`geom_seq_group_label(bracket = TRUE)`** carves your matrix straight into clean, publication-ready clade blocks.

## Group both axes with `seq_groups()` and bracket labels {#grouped}

Here, four phage genomes carry a `clade` metadata column splitting them into **`Clade A`** (`MT108731.1`, `MT118296.1`) and **`Clade B`** (`OQ646790.1`, `OR222515.1`). Notice every single numeric gap uses **source base-pair units** (`x_gap = 5000, y_gap = 5000` inside each clade, widened to **`x_group_gap = 22000, y_group_gap = 22000`** between clades!), and `coord_dotplot(clip = "off")` lets both outer brackets breathe cleanly:

{{example:dotplot-grouped-axes}}

Look straight at the visual payoff: the two tight high-identity blocks inside `Clade A` (bottom-left) and `Clade B` (top-right) jump out instantly as warm yellow diagonals, separated from cross-clade alignments by a crisp `22 kb` white cross!

## Exact `geom_seq_group_label()` arguments for dot plots {#group-label-api}

Verified directly against `man/geom_seq_group_label.Rd`, you attach separate calls for the horizontal (`axis = "x"`) and vertical (`axis = "y"`) margins:

| Argument | Recommended value | Purpose |
| --- | --- | --- |
| `axis` | `"x"` or `"y"` | Targets the horizontal query axis or vertical subject axis |
| `side` | `"top"` (on X) / `"right"` (on Y) | Keeps brackets clear of primary numeric tick labels |
| `bracket` | `TRUE` | Draws a clean spanning bracket tying member sequences together |
| `anchor` | `"center"` (default) | Centers the group name over its spanning bracket |
| `repeat_labels` | `NULL` (default) | Controls label repetition when groups wrap across panels |

## Double-check `x_group_gap` units (source units, NOT fractions) {#gap-units-check}

Because `x_group_gap` and `y_group_gap` replace the inter-sequence gap specifically at **group boundaries**, choosing them relative to `x_gap` makes hierarchy unmistakable. Aim for a **`3×` to `5×` ratio**: on `50–80 kb` phages where `x_gap = 5000`, setting `x_group_gap = 18000–25000` creates an unmistakable visual gutter without shrinking the actual alignment cells. If you accidentally copy a fractional value like `0.08` from outdated docs, the boundary collapses right down to zero!

## Asymmetric grouping: group only one axis or use different schemes {#asymmetric-groups}

Nothing requires X and Y to share identical groups! When comparing a panel of reference chromosomes grouped by *species* (`x_group_by`) against newly sequenced isolates grouped by *sampling year* or *outbreak site* (`y_group_by`), each axis independently declares its own `seq_groups()` specification and `geom_seq_group_label(axis = ...)` call. That matrix instantly exposes whether isolates from one outbreak cluster around a single reference species.

## Ordering groups meaningfully with `seq_groups(order = ...)` {#group-order}

Without `order = c("Clade A", "Clade B")`, grouping follows alphabetical or factor order—which often puts `Outgroup` right in the middle of two sister clades! Always pass an explicit `order` vector matching your phylogenetic tree or experimental chronology so block diagonals form a clean staircase matching Figure 1 of your manuscript.

## Preserving clean space for top and right brackets {#bracket-margin}

Always pair `geom_seq_group_label(bracket = TRUE)` with **`coord_dotplot(clip = "off")`**. Because `side = "top"` floats above the sequence accession labels and `side = "right"` sits outside the numeric right ticks, leaving `clip = "on"` slices those outer brackets straight off the image. Export on a balanced canvas (such as `7.8 × 7.2 in` for a `4 × 4` phage matrix) and verify that `Clade B` on the right clears the `Identity (%)` legend cleanly without touching.

## Combining clade grouping with k-mer layers underneath HSPs {#groups-plus-kmer}

The exact same `layout_dotplot(x_group_by = ..., y_group_by = ...)` layout pairs effortlessly with multi-layer evidence: place faint exact `k`-mer dots (`geom_dotplot_point(alpha = 0.3, size = 0.35)`) first so fine repeat textures show inside every clade block, then stack coloured `geom_dotplot_segment()` HSPs on top so major syntenic alignments pop cleanly right out of the background. See `dotplot-marginal-tracks` in `3.7.9` for a complete worked example combining both layers on these exact four phage genomes.

## Avoiding misleading group labels after dropping sequences {#dropped-seqs}

If you filter your sequence table to focus on three genomes instead of four, inspect the resulting brackets carefully: `seq_groups()` computes spans purely from the members actually plotted on each axis. Keep your `clade` factor levels explicit and check that single-sequence groups still render gracefully with a tidy centered label above their lone column.

## Troubleshooting grouped dot-plot matrices {#groups-troubleshoot}

- **Brackets or clade names disappear completely:** Add `clip = "off"` inside `coord_dotplot()`.
- **Group gutter looks identical to normal `x_gap`:** Check that `x_group_gap` and `y_group_gap` are set in **source units (`bp` / `aa`)** roughly `3–5×` larger than `x_gap`, never fractional numbers like `0.08`.
- **Right-side group label collides with the `Identity (%)` legend:** Place the legend horizontally below using `theme_ggchord_publication()` or widen `ggsave()` by `0.8 in`.
- **Error finding grouping column inside `seq_groups(by = ...)`:** Verify the metadata column (`"clade"`) exists inside the primary `ggchord()` sequence table before adding `layout_dotplot()`.

## Designing hierarchical visual separation: cell border, `x_gap`, and `x_group_gap` {#group-hierarchy}

A well-structured grouped dot plot communicates membership effortlessly at three zoom levels simultaneously: crisp grey cell borders separate individual alignments inside a clade, moderate **`x_gap` / `y_gap`** (`5–10%` of sequence length) give every genome's accession label clear elbow room, and wide **`x_group_gap` / `y_group_gap`** (`3–5×` `x_gap`, strictly in **source coordinate units**) carve unmistakable white highways separating distinct clades, species, or sampling cohorts.

## Handling single-member groups and uneven clade sizes gracefully {#uneven-clades}

Real phylogenies rarely divide neatly into equal-sized pairs (`2 + 2`). You might compare five closely related outbreak isolates (`Clade A`) against one distant outgroup (`Outgroup`). Because `geom_seq_group_label(bracket = TRUE)` scales each bracket span to the true summed length of its member genomes, the `Clade A` bracket spans five columns naturally while the `Outgroup` bracket hugs its lone column neatly—just verify that a long label name like `Environmental outgroup` does not overhang sideways onto the neighbouring `Clade A` label.

## Pairing `side = "top"` and `side = "right"` to avoid tick congestion {#bracket-sides}

By default, primary numeric base-pair ticks (`1`, `50,000`, `83,080`) and axis titles (`Query position (bp)`, `Subject sequence`) occupy the bottom and left edges of a dot-plot matrix. Putting `geom_seq_group_label()` on `side = "top"` (for `axis = "x"`) and `side = "right"` (for `axis = "y"`) balances all four margins gracefully while completely dodging numeric ticks and sequence accession labels—turning every side of the matrix into dedicated, non-overlapping real estate.

## Using `repeat_labels` cleanly when faceting grouped matrices {#group-facets}

When combining `seq_groups()` with `facet_wrap()`, every facet panel shares the exact same grouped axes. Use `repeat_labels` inside `geom_seq_group_label()` thoughtfully so clade headers clarify each panel without cluttering narrow gutters between side-by-side facets. Remember to leave comfortable panel spacing and inspect the combined export at final manuscript dimensions.

## Auditing `clade` group definitions alongside manuscript metadata tables {#group-metadata-audit}

Avoid hard-coding `ifelse(seq_id %in% c(...))` rules inside five separate plotting scripts across a project. Store sequence-to-clade assignments once inside a single version-controlled metadata TSV, join it cleanly via `dplyr::left_join()`, and pass that column straight to `seq_groups(by = "clade")`—so updating a taxonomic label updates every dot plot, collinear figure, and circular overview consistently.

## Verifying `seq_groups()` works identically across `x_group_by` and `y_group_by` {#sync-groups}

In a symmetric clade matrix (`Clade A` and `Clade B` on both axes), assign the exact same `seq_groups(by = "clade", order = c("Clade A", "Clade B"))` object to both `x_group_by` and `y_group_by`. Storing that definition once in a variable (`grp <- seq_groups(...)`) eliminates any risk of mistyping one clade name on X while spelling it differently on Y—which would misalign diagonal blocks straight off the main axis.

## Formatting long clade labels cleanly inside narrow brackets {#long-clade-names}

When a clade contains only one or two short phage genomes, a verbose taxonomic header such as `Gammaproteobacteria_Cluster_I` extends well beyond both ends of its bracket and bumps into neighbouring groups. Shorten labels cleanly inside the metadata column (for instance `Cluster I` or inserting an explicit line break `\n`) before plotting while documenting the full taxonomic definition inside the figure caption.

## Combining grouped dot plots with custom group ordering {#custom-clade-order}

Suppose your study introduces a brand-new phage lineage (`Novel clade`) alongside two well-characterized reference clades (`Ref A`, `Ref B`). Placing `Novel clade` first inside `order = c("Novel clade", "Ref A", "Ref B")` anchors your discovery straight at the bottom-left origin of the matrix where every reader's eye begins scanning—letting readers compare the new lineage directly against both reference blocks effortlessly.

## Double-checking white space around `geom_seq_group_label(bracket = TRUE)` {#group-whitespace}

Before submitting a grouped dot-plot figure, zoom to `100%` on the exported PDF at exact journal width and check all four edges: confirm top clade names clear the upper page margin, right vertical clade names stay parallel to the subject border without grazing the colourbar, and every bracket endpoint aligns precisely with the outer corner of its outermost member sequence box.

## Inspecting group gaps at different export sizes {#group-gap-export}

Although `x_group_gap` is measured in fixed source units (`bp`/`aa`), its visible width in millimetres shrinks proportionally whenever you move from a `12 in` poster draft to a `3.5 in` single-column panel. If the `22 kb` white cross looks crisp at `7.8 in` yet feels hairline-thin at `3.5 in`, nudge `x_group_gap` slightly wider inside that compact column version so the clade hierarchy stays unmistakable.
