In real projects you start from GFF3 and BLAST/PAF files on disk, occasionally compare protein domains measured in amino acids (`aa`), split similarity tiers across facets, and verify final coordinates and label clearance at exact journal dimensions before submitting a manuscript PDF.

This closing lesson brings all four production workflows together for `coord_collinear()`.

## Build linear synteny directly from GFF3 and BLAST files {#from-files}

`ggchord` ships real phage annotation and alignment files under `inst/extdata/tutorial/`. **`read_gff3(path, feature_types = "CDS")`** returns a canonical `ggchord_feature_df`, and **`read_blast(path)`** returns a canonical `ggchord_link_df` with reversed hits already normalized to ascending order while preserving `strand` and `strand2`. Because both tables carry their full schemas, `geom_link_ribbon()` and `geom_gene()` need only visual mappings:

{{example:collinear-from-files}}

## Compare protein domains natively in amino-acid units (`aa`) {#protein}

Linear synteny is equally effective for protein domains and homologous polypeptides. Provide lengths and residue intervals in amino acids (`aa`), set **`domain_type = "cell"`** on `geom_seq_arrow()`, and name the ruler clearly via `scale_seq_continuous("Position (aa)")`:

{{example:collinear-protein-aa}}

Never mix `bp` and `aa` coordinates inside the same panel without explicitly projecting one onto the other (for example with `project_ggchord_features()` or `project_ggchord_links()`).

## Facet alignment tiers side by side with `facet_wrap()` {#facets}

Because `ggchord` extends standard `ggplot2`, **`facet_wrap(~tier)`** splits strong conserved homology (`>= 90%`) from weaker divergent hits (`< 90%`) cleanly across panels while locking every genome row identically:

{{example:collinear-facets}}

When combining facets with quantitative tracks, use `scale_for(..., by = "shared")` to compare peak heights directly across facets, or `by = "panel"` when panels span vastly different ranges.

## Measure, diagnose, and reverse-query coordinates before export {#diagnose}

Before uploading a manuscript figure, measure it once at exact publication dimensions (`160 × 100 mm`, PDF device) with **`measure_ggchord_layout()`**. Reuse that single snapshot for both **`diagnose_ggchord()`** (collision/overflow audit) and **`map_ggchord_position()`** (exact forward/reverse coordinate lookup using **`source_seq_id`** and **`source_position`**):

{{example:collinear-diagnose-query}}

Read the verified output directly:

- **`issues = 0`**: zero overlapping, dropped, or clipped labels at `160 × 100 mm`.
- **`mapped`**: returns exact normalized canvas coordinates (`x`, `y`) and `status = "available"` for `A` at `30 bp` and `B` at `40 bp`.

## Four-block template for reproducible collinear scripts {#template}

Structure every production synteny script into four clean, auditable sections so minor revision requests take seconds rather than rewriting the figure:

1. **Libraries & canonical readers:** Load `ggchord` and `dplyr` explicitly, point to raw GFF3/BLAST/PAF paths under version control, and parse straight through `read_gff3()`, `read_blast()`, or `read_paf()`. Never rename external headers manually inside plotting layers.
2. **Explicit filters & stable keys:** Keep `raw_hits` alongside `clean_hits`, construct deterministic `feature_id` keys (`paste(seq_id, start, end, strand, sep = "_")` or GFF3 locus tags), and print exact row counts before and after filtering so caption statistics stay honest.
3. **Composable plot object (`p`):** Separate `layout_sequences()`, geometry layers (`geom_link_ribbon()`, `geom_seq_arrow()`, `geom_gene()`), label layers, `scale_for()` rules, `annotation_seq_scalebar()`, `coord_collinear(fit = "labels", clip = "off")`, and `theme_ggchord_publication()` cleanly one call per line.
4. **Single measured QA snapshot & export:** Lock `WIDTH`, `HEIGHT`, `UNITS = "mm"`, and `DPI` as named constants at the top of the script. Pass those exact constants to `measure_ggchord_layout()` (running `diagnose_ggchord()` and `map_ggchord_position()` on the same snapshot), `view_ggchord()`, and `ggsave()` so your QA report and exported PDF describe one identical physical figure.

### Cross-platform font and unit discipline

When collaborating across macOS, Linux, and Windows machines, use `grDevices::cairo_pdf` or `ragg::agg_png` with a widely available sans-serif font family so tick widths, wrapped product descriptions, and elbow leader bends match consistently across operating systems. Always record the installed `ggchord` version (`sessionInfo()`) in your supplementary code repository.

### Bridging collinear strips into multi-view figures

Every `coord_collinear()` object plugs seamlessly into **`ggchord_fusion()`** alongside circular maps, chord rings, alignment dotplots, or zoomed nucleotide grids (covered later in the Fusion multi-view chapter). Giving each plot's layers unique `id` values and explicit `scale_for()` bindings lets you reuse standalone figure code directly inside a multi-panel manuscript layout without refactoring.

## Reader functions and pre-submission export checklist {#export-checklist}

| Format | Reader function | Canonical output | Note |
| --- | --- | --- | --- |
| GFF3 annotation | `read_gff3(path, feature_types = "CDS")` | `ggchord_feature_df` | Filter exact feature types upstream |
| BLAST tabular | `read_blast(path)` | `ggchord_link_df` | Normalizes reversed hits to ascending bounds |
| PAF (`minimap2`) | `read_paf(path)` | `ggchord_link_df` | Preserves query/target strand metadata |
| GenBank (`.gb`/`.gbk`) | `read_genbank(path)` | Sequence + features | Optional Biopython decoder via `GGCHORD_PYTHON` |

1. **Lock preview and export dimensions:** Check with `view_ggchord(width = 180, height = 110, units = "mm")` and export with the exact same dimensions in `ggsave()`.
2. **Export vector PDF/SVG for publication:** Use `grDevices::cairo_pdf` or SVG for crisp ticks, arrows, and labels; use `300–600 dpi` white-background PNG (`ragg::agg_png`) for slides and web previews.
3. **Archive thresholds alongside raw data:** Keep `raw_hits`, `clean_hits`, and exact filter criteria together under version control so any reviewer question can be reproduced in seconds.
4. **Combine into multi-panel figures effortlessly:** Any finished `coord_collinear()` plot plugs straight beside chord, dotplot, or zoomed sequence views inside `ggchord_fusion()`.

## Common production troubleshooting across GFF3, BLAST, facets, and QA {#workflow-troubleshoot}

Before shipping a real-data pipeline to collaborators, watch out for four subtle issues that surface frequently when transitioning from small toy tables to disk files:

- **Version suffixes stripped by spreadsheet editors:** Never open and re-save BLAST or sequence length tables in Excel if accessions carry `.1` / `.2` suffixes or long gene IDs—parse directly from plain-text TSV/GFF3 via `read_blast()` and `read_gff3()`.
- **Coordinate mismatch between GFF3 and sequence table:** If `read_gff3()` returns features with `end` slightly exceeding `length`, verify you paired the GFF3 file with its exact matching FASTA release rather than an older assembly revision.
- **Forgetting `source_seq_id` and `source_position` inside `map_ggchord_position()`:** Always use those exact canonical column names when running reverse or forward coordinate lookups against a measured snapshot (`measure_ggchord_layout()`), and inspect `status` (`"available"`) to verify every requested point resolved cleanly.
- **Mixing `facet_wrap()` with incompatible track scales:** When faceting rows carrying quantitative tracks, confirm whether readers expect identical vertical heights across panels (`by = "shared"`) or independent magnification (`by = "panel"`), and document that choice briefly in the figure legend so cross-facet comparisons remain completely honest.
- **Exporting tiny raster screenshots instead of vector PDFs:** Screenshots blur nucleotide ticks and leader elbows immediately during journal proofing. Keep vector PDF (`cairo_pdf`) or SVG as the canonical submission artifact and regenerate PNG previews (`300–600 dpi`) directly from the exact same script and dimension constants.

## Working cleanly with protein and multi-source evidence {#workflow-protein-tips}

When applying `coord_collinear()` to protein domain comparisons (`domain_type = "cell"`), remember that alignment tools such as BLASTP or HMMER emit coordinates directly in amino-acid residues rather than nucleotide bases. Declare `domain_type = "cell"` on both your sequence metadata table and `geom_seq_arrow()`, keep axis titles explicit (`"Position (aa)"`), and attach Pfam or InterPro domain blocks with `geom_feature()` and `position_lanes()` (or `position_follow()` when nesting motifs inside longer domains).

If a downstream reviewer asks how a protein figure relates to its underlying nucleotide operon, build both panels cleanly in one script—one `coord_collinear()` plot in `bp` and one in `aa`—and link or arrange them side by side via `ggchord_fusion()` without ever mixing incompatible units on the same ruler.

### Archiving diagnostic checks for effortless revision

Saving `diag$issues` row counts and the `map_ggchord_position()` verification table directly as a plain-text log beside your exported PDF provides instant peace of mind whenever revisiting a manuscript months later. If zero collisions occurred at `160 × 100 mm`, you can update a legend label or colour palette with complete confidence that every annotation still fits cleanly inside the page. Treating raw inputs as read-only, filters as explicit code, and QA plus export as one shared physical canvas makes every synteny figure effortless to reproduce years later.
