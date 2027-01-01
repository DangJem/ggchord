How do you display individual nucleotides from a 57 kb viral genome or keep internal alignment gaps intact while zooming into a catalytic motif? A reference name and start/end bounds alone can never supply real letters — `ggchord` refuses to invent characters from missing metadata. Instead, `fusion_magnify_auto(..., level = "residue")` reads **only registered, source-mapped observations**: either a single prepared backbone residue layer (`geom_residue_tile()` / `geom_residue()`) on a sequence-path plot, or a source-backed `coord_grid()` alignment panel.

## Workflow 1: Zoom a whole reference to single bases {#register}

The package's `genome_comparison_example$sequences` stores the complete 57,367 bp DNA string for `OQ646790.1`. Keep the `sequence` column and declare `"DNA"` explicitly when extracting target residues; the printed summary omits the long sequence string for readability.

{{step:fusion-character-window:source}}

For your own FASTA file, pass `keep_sequence = TRUE` and `alphabet = "DNA"` to `read_fasta_lengths()`. Next, extract the eight bases `11,014–11,021` with `as_ggchord_residues(reference, "DNA")` and register them on the whole-genome overview via `geom_residue_tile(data = observations, alphabet = "DNA")`. At whole-genome scale those eight bases shrink to a hairline mark on the ruler, yet registering them explicitly tells `fusion_magnify_auto()` where verified base observations live.

{{step:fusion-character-window:overview}}

Define the exact one-based closed window `11,014–11,021` (near the start of CDS `WGH15551.1` at `11,006 bp`):

{{step:fusion-character-window:window}}

Calling `fusion_magnify_auto(..., level = "residue")` with a single-column layout (`ncol = 1`) locates that stretch right past the `10,000 bp` tick and expands the eight registered bases into legible square tiles reading **ATCCAAGG** from left to right. Passing `detail = function(plot) plot + guides(x = guide_axis(n.dodge = 2))` staggers alternating tick labels across two rows so every base lines up cleanly with its exact source position.

{{example:fusion-character-window}}

Remember that the `detail` editor callback for residue zooms must preserve the registered source cell data frame (`identical(view$data, registered)`). Adding axes, guides, titles, or themes is safe; replacing the data frame or dropping `coord_grid()` fails immediately.

## Workflow 2: Zoom a gapped alignment while preserving gaps {#alignment}

When your starting point is a multiple sequence alignment (`coord_grid()`) instead of an unaligned reference, internal gaps (`-`) carry essential positional meaning. To enable source-backed magnification from `coord_grid()`, register real source metadata via `as_ggchord_alignment(..., source_data = src_meta)`. Without `source_data`, `as_ggchord_alignment()` marks rows as `source_scope = "fragment"`, and `fusion_magnify_auto()` intentionally refuses to zoom fragment coordinates as if they were verified genome coordinates.

In the example below, `RefA` contains a two-base deletion (`--`) between source bases `6` (`C`) and `7` (`A`). Zooming `RefA` bases `4–11` with `expand = 1` automatically derives the `3–12 bp` window, preserves both internal gap columns directly inside the detail strip, and maps the non-gap tick labels directly back to their true source positions (`3, 4, 6, 7, 8, 10, 12`) — the two `--` cells intentionally carry no source position at all!

{{example:fusion-character-alignment}}

Notice how cleanly `ggchord_magnify_residue_alignment()` handles both panels: the overview shows alignment column indices (`1..41`) across all three rows (`RefA`, `RefB`, `RefC`), while the zoomed detail shows true `Source position (bp)` beneath each occupied cell of `RefA` and retains `parent_alignment_row` provenance in the underlying data table. If the zoomed alignment belongs to a single contiguous block containing internal gaps, every gap between the requested `start` and `end` stays intact.

## Physical cell sizing and readability caps {#sizing}

Default automatic residue details are governed by explicit physical size limits in `R/magnify-residue.R` so short motifs never blow up into giant poster tiles:
- **10 mm ceiling**: default character detail sets `ggchord_max_cell_mm = 10`, capping individual square tiles at 10 mm wide even on a huge canvas.
- **Glyph-fit gate in `level = "auto"`**: before upgrading a panel to characters, `ggchord_magnify_residue_fit()` checks real font metrics (with a 15% safety margin) for the full alphabet against the target panel's physical millimetre rectangle. If letters would collide or overflow, Fusion stays at Feature level and records `level_reason = "glyphs_do_not_fit"`.
- **Single-alphabet rule**: a single residue detail view cannot mix `DNA`, `RNA`, and `AA` rows (`split mixed alphabets across residue views`). Build separate panels when zooming both nucleotide and translated protein motifs side-by-side.

## Checklist before building a character zoom {#checklist}

Confirm four prerequisites whenever `level = "residue"` rejects an input:
1. Exactly one prepared backbone residue layer (`geom_residue()` or `geom_residue_tile()`) exists on a sequence-path overview, **or** the overview is a registered `coord_grid()` plot.
2. For `coord_grid()` overviews, rows carry `source_data` provenance (`source_scope = "source"`, not `"fragment"`).
3. Every base inside `[start, end]` (including expanded margins) is present without duplicates in the registered observations.
4. No explicit `detail_coord` argument was passed alongside `level = "residue"`, because character zoom always renders on `coord_grid()`.


## How overview and detail cell sizes coordinate automatically {#auto-ratio}

When both the overview and the derived detail are default character plots (`inherits(view, "ggchord_grid_plot")` using default `coord_grid()` parameters without manually locked `ratio`, `xlim`, `ylim`, or `panel.widths`), `ggchord_build_fusion_core()` measures the detail panel **first**. It computes the detail's physical cell width in millimetres (`abs(panel_mm[1] / diff(x_range))`) and caps the overview's cell width at **75%** (`limit <- min(widths) * 0.75`) of that detail width. That subtle constraint prevents a quirky edge case where a short 15-column overview displayed on a wide top row would actually draw **larger** letters than the zoomed detail panel underneath it! Setting an explicit `coord_grid()` ratio, custom text size, or `panel.widths` overrides that automatic cap whenever you need manual typography control.

## Negative-strand rows and reverse display orientation {#strand-reversal}

Biological orientation never scrambles observed letters. When a reference window is displayed in reverse orientation (`orientation = -1` in `layout_sequences()`), `ggchord_magnify_residue_reference()` orders `pos` in descending order across left-to-right display columns while keeping the original `letter` column intact and recording `strand = "-"`. Similarly, for a source-backed `coord_grid()` alignment created with `source_data$strand = "-"`, `as_ggchord_alignment()` verifies DNA/RNA reverse-complement bases against the forward reference string and records decreasing `pos` coordinates directly inside `cells` so every zoomed tick label still tracks true genomic coordinates.

## Common error messages in `level = "residue"` and exact fixes {#residue-errors}

| Error message | Underlying reason in `R/magnify-residue.R` | Exact fix |
| --- | --- | --- |
| `need_one_prepared_residue_layer` | Overview has zero or two+ backbone residue layers (`geom_residue()` / `geom_residue_tile()`) | Keep exactly one prepared residue layer with a real data frame (not an unexecuted callback) |
| `incomplete_residue_window` | One or more positions in `[start, end]` are missing or duplicated in the registered layer | Filter or build the full contiguous range with `as_ggchord_residues()` before adding `geom_residue_tile()` |
| `residue interval must match one source-backed character row` | `coord_grid()` came from raw strings without `source_data`, so `source_scope` is `"fragment"` | Supply `source_data = data.frame(row_id, seq_id, start, strand, source_length)` in `as_ggchord_alignment()` |
| `detail_coord applies to Feature detail` | Passed `detail_coord` alongside `level = "residue"` | Remove `detail_coord`; residue zooms always project onto `coord_grid()` |
| `split mixed alphabets across residue views` | Rows inside one detail span mix `"DNA"`, `"RNA"`, or `"AA"` | Create separate Fusion panels for nucleotide vs. amino-acid zooms |

Always run `export_ggchord_layout(comp, stages = "geometry")$geometry$residue_cells` whenever you need to audit exact exported cell coordinates, `source_pos`, and gap flags in downstream scripts or figure legends.


## Practical readability rules for sequence-level zoom figures {#readability}

Character-level zooms carry maximum information per pixel, so subtle typography choices make a dramatic difference between a crisp publication strip and a cramped barcode:
- **Keep zoomed motifs short (roughly `8–60` columns)**: on a standard `180 mm` double-column page, `60` columns give each tile about `2.5–3 mm` — plenty of room for uppercase monospace letters — whereas `120` columns compress letters below legible print size.
- **Stagger dense coordinate ticks**: use `guides(x = guide_axis(n.dodge = 2))` whenever consecutive bases are all labelled, or specify explicit sparse breaks (such as `start`, every `10 bp`, and `end`) on `scale_seq_discrete()` for longer `40–60 bp` coding stretches.
- **Verify gap-aware alignment captions**: explicitly state in your caption whether bottom tick labels show **alignment column numbers** or **source genomic positions (`bp` / `aa`)**, and note that internal gaps (`-`) intentionally carry no source coordinate.

Following those three habits ensures readers can move effortlessly from a 50 kb genome arc down to an exact catalytic triad or start codon (`ATG`) without losing their positional bearings for even a second. In the six-panel flagship study (`case-fusion`), notice how panel **F** applies the exact same contract to display the first 60 nucleotides (`11,006–11,065 bp`) of CDS `WGH15551.1` right beneath its gene-cluster context in panel **E**.


Remember also to archive the exact source FASTA or alignment file beside your figure script: because `ggchord` never manufactures missing nucleotides from coordinates alone, rerunning a character zoom requires the original verified sequence strings verbatim.
