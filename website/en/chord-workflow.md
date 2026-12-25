So far we built chord diagrams from pre-loaded data frames or compact teaching tables. In everyday research you start from bioinformatics files on disk (GFF3 annotations, BLAST tabular outputs), work with protein sequences measured in amino acids (`aa`), split subsets across facets, and verify the exact physical layout before submitting a manuscript figure.

This closing lesson ties all four practical workflows together using real files bundled right inside `ggchord`.

## Build a chord diagram directly from GFF3 and BLAST files {#from-files}

`ggchord` ships real bacteriophage annotation and alignment files under `inst/extdata/tutorial/`. **`read_gff3()`** reads coding annotations (`feature_types = "CDS"`) and **`read_blast()`** reads standard 12-column BLAST tabular output—both return canonical S3 tables (`ggchord_feature_df` and `ggchord_link_df`) with reversed alignment coordinates already normalized to ascending order while preserving biological `strand` and `strand2`.

Because both tables carry their canonical schemas, `geom_link_ribbon()` and `geom_gene()` need only visual mappings (`fill = identity_pct` and `fill = strand`):

{{example:chord-from-files}}

Notice how short and readable the plotting pipeline becomes when using dedicated readers: zero manual column renaming, zero hand-written strand flipping, and immediate visual verification of `MT108731.1` against `MT118296.1` straight from disk.

## Draw native protein chord diagrams in amino-acid units (`aa`) {#protein}

Chord diagrams are not restricted to nucleotide coordinates. When comparing protein domains or homologous peptide regions, supply protein lengths and aligned residue intervals in amino acids (`aa`) and pass **`seq_unit = "aa"`** onto `geom_seq_arrow()` so coordinate checks and exported metadata preserve the exact unit:

{{example:chord-protein-aa}}

Never mix `bp` and `aa` coordinates inside the same chord panel without explicitly projecting one onto the other (for example via `project_ggchord_features()` or `project_ggchord_links()`). Naming the axis title `scale_seq_continuous("Position (aa)")` makes the molecular unit unmistakable to readers.

## Compare alignment tiers side by side with `facet_wrap()` {#facets}

Because `ggchord` extends standard `ggplot2`, you can split links into panels using **`facet_wrap()`**—for example separating strong homology (`>= 90%`) from more divergent matches (`< 90%`) while holding every sequence backbone identical across panels:

{{example:chord-facets}}

Faceting eliminates the visual competition between faint divergent ribbons and bright conserved blocks. When combining facets with quantitative tracks, remember that `scale_for(..., by = "shared")` keeps track Y axes locked across panels for direct height comparison, whereas `by = "panel"` lets each facet train its own Y range independently.

## Reader functions for canonical bioinformatics inputs {#readers}

`ggchord` intentionally separates file parsing from plotting: `geom_*()` layers never read files from disk, run aligners, or guess format-specific headers. Start every reproducible script with the reader matching your raw format so ascending intervals, biological `strand` / `strand2`, and S3 provenance classes are established immediately:

| File format | Reader function | Canonical output class | Key note |
| --- | --- | --- | --- |
| GFF3 annotation | `read_gff3(path, feature_types = "CDS")` | `ggchord_feature_df` | Filter exact feature types upstream (`"CDS"`, `"gene"`, `"tRNA"`) |
| BLAST tabular (`outfmt 6`) | `read_blast(path)` | `ggchord_link_df` | Normalizes reversed hits to ascending `start <= end` with `strand2 = "-"` |
| PAF (`minimap2`) | `read_paf(path)` | `ggchord_link_df` | Retains query/target alignment coordinates and strand orientation |
| GenBank (`.gb`/`.gbk`) | `read_genbank(path)` | Bundle of sequence + features | Uses optional Biopython helper via `GGCHORD_PYTHON` when configured |

### Keeping molecular units (`bp` vs. `aa`) and facets honest

- **Never mix coordinate units silently:** Nucleotide lengths (`bp`) and protein lengths (`aa`) carry incompatible coordinate scales. Declare `seq_unit = "aa"` explicitly on protein backbones (`geom_seq_arrow(seq_unit = "aa")`) and label the ruler clearly (`scale_seq_continuous("Position (aa)")`) so readers never misread residue positions as DNA bases.
- **Choose `by = "shared"` or `by = "panel"` deliberately when faceting tracks:** Under `facet_wrap()`, `scale_for(..., by = "shared")` locks track Y axes across every facet for faithful peak-height comparison, while `by = "panel"` adapts each facet's Y axis independently when comparing regimes separated by orders of magnitude.

## End-to-end pre-submission export checklist {#export-checklist}

Before uploading a final figure to a journal portal, run through these four quick checks in the exact same R script that builds the plot:

1. **Match preview and export dimensions:** Inspect with `view_ggchord(width = 180, height = 140, units = "mm")` and export with the *exact same* `width`, `height`, and `units` in `ggsave()` so every millimetre-based label, leader line, arrow head, and backbone thickness stays identical.
2. **Choose vector output for line work:** Export journal figures to **PDF** (`ggsave("chord.pdf", ..., device = grDevices::cairo_pdf)`) or **SVG** so ticks, arrows, and typography stay razor-sharp at any zoom level. Use **300–600 dpi PNG** (`bg = "white"`) for slides, web pages, and supplementary previews.
3. **Run `diagnose_ggchord()` once on the measured layout:** Confirm `issues == 0` (or inspect every flagged collision/overflow row explicitly) at the target physical dimensions rather than eyeballing a tiny IDE plot pane.
4. **Archive the exact data-filtering parameters alongside the plot:** Keep `raw_links`, `clean_links`, and the script's `read_*()` calls together under version control so any reviewer question about missing short hits or cropped windows can be verified in seconds.

## Reproducibility template for real chord scripts {#template}

A reliable research figure script should read cleanly six months later when a reviewer asks for a slight tweak to a colourbar or sample order. Structure every production chord script into four predictable blocks:

1. **Libraries & raw input paths:** Load `ggchord` and `dplyr` explicitly, point to raw GFF3/BLAST/PAF paths (never hard-coded temporary files), and parse directly with `read_gff3()`, `read_blast()`, or `read_paf()`.
2. **Explicit filtering & key generation:** Compute any deterministic `feature_id` keys, apply documented length/identity filters, and save `raw_links` alongside `clean_links` so row counts stay auditable.
3. **Composable plot object (`p`):** Keep `layout_sequences()`, geometry layers (`geom_link_ribbon()`, `geom_seq_arrow()`, `geom_gene()`), label layers, `scale_for()` rules, `coord_chord(fit = "labels")`, and `theme_ggchord_publication()` cleanly separated one call per line.
4. **Measured QA & export:** Measure once with `measure_ggchord_layout()`, confirm `diagnose_ggchord()` reports clean geometry at your exact journal column size, and save vector PDF/SVG with the identical `width`, `height`, and `units` via `ggsave()`.

### Passing chord plots downstream into multi-panel figures

Because every `ggchord` object behaves cleanly inside the layout ecosystem, a finished chord diagram can sit seamlessly beside a collinear synteny strip, a pairwise dotplot, or a zoomed sequence alignment inside **`ggchord_fusion()`** (covered later in the Fusion multi-view chapter). Giving each panel's layers unique `id` values and explicit `scale_for()` rules ensures your standalone chord script plugs into a multi-panel publication figure with almost zero refactoring.

## Measure, diagnose, and reverse-query coordinates before export {#diagnose}

Before dropping a finished chord PDF into a manuscript, verify that zero labels collide or overflow at your exact publication dimensions—and confirm how any biological coordinate maps onto the final rendered canvas.

Passing a plot to **`measure_ggchord_layout()`** runs the physical layout solver once at `160 × 110 mm` (PDF device). You can then reuse that single snapshot across **`diagnose_ggchord()`** (collision and overflow audit) and **`map_ggchord_position()`** (exact forward/reverse coordinate lookup between `"source"`, `"local"`, and `"display"` spaces):

{{example:chord-diagnose-query}}

Read the console output directly:

- **`issues = 0`**: zero overlapping, dropped, or clipped annotations at `160 × 110 mm`.
- **`mapped`**: returns the exact normalized display coordinates (`x`, `y`) and `status = "available"` for position `30 bp` on **A** and `40 bp` on **B**.

Because all three inspection tools share the exact same measured layout snapshot, your diagnostic report, coordinate lookups, and exported `ggsave(..., width = 160, height = 110, units = "mm")` PDF are guaranteed to describe one identical physical figure. Even better, re-running those two checks after any change to `start_angle`, `wrap`, or export dimensions takes only a fraction of a second—catching silent label collisions or clipped accession strings automatically before a single manuscript PDF leaves your computer. For complete reproducibility in a paper's supplementary repository, record `sessionInfo()` (or the installed `ggchord` version) alongside your reader script and keep the final exported figure's `width`, `height`, `dpi`, and `units` as named constants at the top of the file so both `measure_ggchord_layout()` and `ggsave()` always stay locked to the exact same physical canvas. When collaborating across macOS, Linux, or Windows machines, prefer `ragg::agg_png` or `grDevices::cairo_pdf` with a cross-platform sans-serif font family so tick widths, wrapped product descriptions, and elbow leader geometry reproduce identically regardless of the host operating system or graphics backend.
