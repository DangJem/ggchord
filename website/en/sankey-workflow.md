Once a Sankey comparison graduates from toy examples to reproducible research pipelines, four production topics tie everything together: **isolating multiple visual scales with `scale_for()`**, **choosing clean `theme_ggchord_*()` presets**, **parsing real GFF3 and BLAST files alongside `facet_wrap()`**, and **auditing rendered coordinates programmatically with `measure_ggchord_layout()`, `diagnose_ggchord()`, and `map_ggchord_position()`**.

## Isolate three simultaneous scales with `scale_for()` {#scoped-scales}

A real Sankey plot frequently encodes continuous nucleotide identity on ribbons (`id = "hits"`), discrete `+`/`-` polarity on CDS arrows (`id = "genes"`), and quantitative depth bars on an outer track (`track = "depth"`) inside one single plot expression. Wrapping each scale inside **`scale_for()`** prevents global `fill` and `y` collisions completely:

{{example:sankey-scoped-scales}}

Notice the clean precedence hierarchy enforced across every `ggchord` view: **applicable local `scale_for()` scales override global user `scale_*()` scales, which override built-in presets and inferred defaults**. Remember also that `scale_for(scale_fill_strand(...), layers = "genes")` binds purely to `"genes"`, while `scale_for(scale_y_continuous("Depth", limits = c(0, 10)), tracks = "depth")` locks only the depth column track without touching primary sequence ticks!

## Compare `theme_ggchord_minimal()`, `publication()`, and `dark()` {#themes}

Themes alter **strictly non-data styling**—canvas background, typography, legend spacing, and tick ink—leaving every genomic coordinate and ribbon polygon completely unchanged:

{{example:sankey-themes-compare}}

Choose the preset fitting your publication medium:

- **`theme_ggchord_minimal()` (left):** Zero visual clutter—perfect for HTML notebooks, slide embeds, and multi-panel `ggchord_fusion()` strips.
- **`theme_ggchord_publication()` (middle):** Balanced crisp typography and print-ready margins tailored for journal PDF and SVG submissions (`case-sankey.R` starts here and adds only a warm `#FFFCF5` background and bottom legend stack).
- **`theme_ggchord_dark()` (right):** Deep charcoal background suited for dark-mode keynotes; remember to lighten dark backbone strokes (`colour = "grey85"`) explicitly so spines stay sharp on dark slides.

## Build a complete Sankey plot straight from GFF3 and BLAST files {#from-files}

In everyday bioinformatics workflows, load raw annotations and alignments explicitly using **`read_gff3()`** and **`read_blast()`** rather than hand-crafting tables:

{{example:sankey-from-files}}

Always construct `seqs` from complete molecule lengths (`read_fasta()` or `data.frame(seq_id, length)`) so rulers reflect true full genomes rather than stopping at the farthest hit, and keep `dplyr::filter()` thresholds (`identity_pct >= 80`, CDS length `>= 1200`) explicit right inside your script so reviewers can reproduce every decision transparently.

## Split identity tiers cleanly with `facet_wrap()` {#facets}

When strong syntenic cores (`>= 90%` identity) and weaker ancestral matches (`< 90%`) crowd the same corridor, **`facet_wrap(~tier, ncol = 2)`** splits links into two side-by-side mirrored comparisons sharing the exact same four-genome skeleton:

{{example:sankey-facets}}

Keep the faceting column (`tier`) strictly inside `hits` (never inside `seqs`) so every facet retains all four genomes uniformly, and let `scale_fill_identity_pct()` lock `[0, 100]` globally so colour hues stay strictly comparable across both panels!

## Measure, diagnose, and notice how `map_ggchord_position()` mirrors both banks {#diagnose}

Running **`measure_ggchord_layout()`**, **`diagnose_ggchord()`**, and **`map_ggchord_position()`** verifies physical geometry at your exact target export size (`160 × 130 mm` PDF):

{{example:sankey-diagnose-query}}

Read the exact printed output carefully—it reveals **one unique Sankey behaviour** every automation engineer must know:

1. **`map_ggchord_position()` requires `source_seq_id` and `source_position`:** Passing `seq_id`/`pos` fails validation loudly.
2. **Each source coordinate returns *two* display rows (one per mirrored bank):** Querying `A 30` and `B 40` (`2` rows in) yields **`4` rows out**—`A 30` appears at `x = 0.310` (left query column) *and* `x = 0.579` (right subject column), both sharing the exact same vertical `y = 0.825`! That accurately reflects the mirrored physical layout on screen.
3. **Successful lookups report `status = "available"`:** Check `nrow(diag$issues) == 0` and `status == "available"` (not `"ok"`) before feeding coordinates into downstream automated overlays.

## End-to-end Sankey production checklist {#workflow-checklist}

| Stage | Recommended function | What to verify |
| --- | --- | --- |
| 1. Ingest & filter | `read_gff3()`, `read_blast()`, `dplyr::filter()` | Complete molecule lengths in `seqs`; explicit thresholds recorded |
| 2. Orient & space | `layout_sequences(gap, group_gap)` + `coord_sankey(column_gap)` | Named `orientation`; `column_gap` sized to panel width; no `segment_gap` |
| 3. Route & annotate | `geom_link_ribbon(route = "curve", avoid = "smooth")` | Use `"left:"`/`"right:"` for per-bank layers; no `route = "shared"` |
| 4. Scale & label | `scale_for()`, `coord_sankey(fit = "labels", clip = "off")` | Left outward `side = "negative", hjust = 1`; right `"positive", hjust = 0` |
| 5. Audit & export | `measure_ggchord_layout()`, `diagnose_ggchord()`, `ggsave()` | `issues = 0`; expect 2 mirrored rows per source position; matching dimensions |

## Troubleshooting workflow errors {#workflow-troubleshoot}

- **`map_ggchord_position()` returns twice as many rows as expected:** On `coord_sankey()`, every sequence is mirrored twice—each source position maps cleanly onto both the left query bank and right subject bank!
- **Automated check for `status == "ok"` fails:** Expect **`status == "available"`**.
- **Error `Discrete value supplied to continuous scale`:** Isolate `hits` and `genes` fill scales with `scale_for(..., layers = ...)`, and track fill scales with `layers = NULL, tracks = "<id>"`.
- **Dark theme hides black spines:** Set explicit `colour = "grey85"` on `geom_seq_arrow()` when using `theme_ggchord_dark()`.
- **Facet drops a genome from one panel:** Keep the faceting variable solely inside `hits` rather than `seqs`.

## Designing accessible, colourblind-safe Sankey palettes {#accessibility}

Because Sankey diagrams routinely layer continuous identity ribbons (`scale_fill_identity_pct()`), discrete strand arrows (`scale_fill_strand()`), and categorical backbone colours (`scale_colour_sequence()`), keep ink hierarchy disciplined across **three tiers**: primary homology flows carry moderate opacity (`alpha = 0.45–0.55`) using the perceptually uniform Viridis-inspired blue–green–yellow ramp; structural spines use calm neutral dark grey (`"grey30"`) or restrained lineage hues; and fine borders, ticks, and elbow leaders (`segment_linewidth = 0.18–0.28`) stay muted so readers never suffer visual fatigue. Checking your finished figure in both full colour and quick grayscale preview confirms luminance contrast holds up in black-and-white printouts.

## Deciding when a Sankey layout hits its natural genome-count limit {#density-limit}

Every visualization projection has an honest sweet spot. **`coord_sankey()` excels at `2` to `5` genomes** (or `4` genomes with `<= 25` core alignments, as shown in `case-sankey.R`), where mirrored columns remain tall, S-curves stay airy, and every CDS name reads effortlessly on both flanks. Between **`6` and `8` genomes**, switch on `bundle_ggchord_links()` or split subsets via `facet_wrap(~tier)` so corridors stay clean. Beyond **`8` genomes** with dense all-against-all links, move directly to **`coord_chord()`** (which uses the entire circular interior instead of repeating every molecule twice) or **`coord_dotplot()`** (for compact matrix overview)!

## Wrapping repeatable Sankey reports inside a small team helper {#reusable-helper}

When your lab produces identical phage or plasmid comparison panels every week, extract the shared `ggchord()` layer stack into a concise helper function accepting `(seqs, hits, genes = NULL, column_gap = 55, axis = "y")` while keeping `read_gff3()`, `read_blast()`, and `dplyr::filter()` thresholds explicitly outside the helper. Every collaborator logs biological cutoffs cleanly at the top of their analysis script while generating uniform, publication-ready mirrored figures automatically.

## Checking device consistency with `measure_ggchord_layout()` {#device-consistency}

Remember that **physical parameters (`column_gap`, `gap`, `thickness`, `offset`, `wrap`, text `size`) never scale proportionally when you drag the RStudio preview window wider or narrower**. Once you pick a final journal size (for example `160 × 130 mm` for a standard double-column diagram or `12 × 16 in` for a full-page flagship), run `measure_ggchord_layout()`, `diagnose_ggchord()`, and `ggsave()` using the **exact same dimensions** so zero surprises appear during final proof review!

## Automating `suggest_sequence_layout()` on scrambled Sankey quartets {#sankey-auto-order}

Before writing manual `order` and `orientation` vectors on a four- to six-genome comparison, call **`suggest_sequence_layout(seqs, hits)`** once during exploratory setup and plug its returned `$order` and named `$orientation` directly into `layout_sequences()`. Just as on `coord_spokes()` and `coord_chord()`, automatic ordering never alters your data—it merely places strongly homologous pairs adjacent and flips reverse-strand genomes consistently so crossing ribbons untangle instantaneously across the mirrored corridor!

## Keeping `facet_wrap()` scales honest across comparative tiers {#facet-honesty}

When comparing `Identity >= 90%` versus `Identity < 90%` side by side via `facet_wrap(~tier, ncol = 2)`, check three subtle invariants: verify `scale_fill_identity_pct()` locks `[0, 100]` uniformly across both panels (never rescaling each panel individually to its local min/max!); ensure `tier` exists strictly inside `hits` rather than `seqs` so both facets show all four reference sequences; and remember to cite total unfiltered HSP counts in your caption so readers understand what fraction lands in each tier.

Documenting your package version, exact filter cutoffs, and export dimensions right alongside the final `ggsave()` script ensures every Sankey figure remains reproducible months later across different machines, R versions, and journal revision rounds without guesswork.

Following these five stages in order keeps complex multi-genome Sankey analyses calm, transparent, and easy to revisit during peer review.
