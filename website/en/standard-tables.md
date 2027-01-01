A reference table says how long each source is. A layer describes what was observed there. You can draw two relationships without copying either reference. Prepare each source separately and inspect the tables before adding geometry.

## From strings to columns {#prepare}

```{.r}
library(ggplot2)
library(ggchord)
raw <- c(A = "AACCGGTT", B = "AACCTGTT")
ref <- as_ggchord_seq(raw, alphabet = "DNA")
feature <- data.frame(seq_id = "A", start = 2, end = 4, type = "CDS")
link <- data.frame(
  seq_id = "A", start = 2, end = 4,
  seq_id2 = "B", start2 = 3, end2 = 5,
  strand = "+", strand2 = "-"
)
ref[c("seq_id", "length")]
head(feature)
head(link)
p <- ggchord(ref) +
  geom_seq(aes(seq_id = seq_id, length = length)) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, fill = type),
    data = feature
  ) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2
    ),
    data = link
  )
p + coord_collinear()
p + coord_chord()
p + coord_spokes()
p + coord_sankey()
cells <- as_ggchord_grid(raw, alphabet = "DNA")
ggchord(cells) +
  geom_seq(aes(seq_id = seq_id, length = length), data = ref, shape = "none", inherit.aes = FALSE) +
  geom_grid() +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end),
    data = feature, inherit.aes = FALSE
  ) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2
    ),
    data = link, inherit.aes = FALSE
  ) +
  coord_grid()
```

The coordinate determines how `ggchord(data = ...)` uses the default table at build time. Continuous views use the reference table. `coord_grid()` uses the cell table. The Grid example supplies the complete reference in its own `geom_seq()` layer to validate the source positions.

Both references have length 8. Bases 2–4 occupy three cells, with edges at 1 and 4. `strand2` describes the second endpoint, not an arrow or a display reversal. Different layers can map the same metadata with `aes(fill = type)` or `aes(y = depth)`. Use `as_ggchord_feature()` with `columns` for an external table, or for a GRanges object without a column map. Do not use aesthetics to rename structural columns.

## Canonical typed tables vs. plain data frames {#canonical-tables}

Dedicated file readers (`read_*()`) and preparers (`as_ggchord_*()`) validate coordinates, normalize reversed alignment spans into ascending one-based closed intervals (`start <= end`, `start2 <= end2`) with true biological strands in `strand` / `strand2`, and attach a canonical table class:

| Bioinformatics input | Reader / preparer | Canonical class | Automatic structural columns |
| --- | --- | --- | --- |
| Reference lengths / FASTA | `read_fasta_lengths()` / `as_ggchord_seq()` | `ggchord_seq_df` | `seq_id`, `length`, `domain_type`, `topology` |
| Gene / feature annotations | `read_gff3()` / `read_genbank()` / `read_bed()` | `ggchord_feature_df` | `seq_id`, `start`, `end`, `strand`, `feature_id` |
| Pairwise alignments | `read_blast()` / `read_paf()` / `read_delta()` | `ggchord_link_df` | `seq_id`, `start`, `end`, `seq_id2`, `start2`, `end2`, `strand`, `strand2` |
| Quantitative signals | `read_bedgraph()` / `read_bigwig()` | `ggchord_signal_df` | `seq_id`, `start`, `end`, `value` |
| Multiple sequence alignments | `read_aligned_fasta()` / `as_ggchord_alignment()` | `ggchord_alignment` | Passed directly to `ggchord(aln)` |

When a table carries its canonical class (also preserved by `filter_ggchord_links()` and routine `dplyr::filter()` / `mutate()`), layers recognize its structural columns automatically so you only map visual aesthetics such as `aes(fill = identity_pct)` or `aes(label = seq_id)`. If you combine multiple files with `bind_rows()` or start from a plain `data.frame`, either wrap it once with `as_ggchord_*()` or declare structural roles explicitly in `aes()` — using named mappings (`aes(seq_id = chrom, length = bp)`) or `ggchord::aes()` positional shorthands (`ggchord(df, aes(chrom, bp))`). `ggchord` never silently guesses column names on untyped data frames.

## Field dictionary {#fields}

Scientific IDs are strings. Reference ID and length are never missing. Coordinates are exact integers, one-based except for cuts. A reference defaults to `bp`; declare `aa` for amino acids. Use `linear` or `circular` for known topology, independently of the view. A sequence column is metadata to the plot. Use `alignment_length` for HSP columns and `identity_pct` on a 0–100 scale. Neither a single-base endpoint nor a missing strand proves forward traversal.

| Role | Required fields | Selected optional fields | Rule |
| --- | --- | --- | --- |
| `reference` | `seq_id length` | `domain_type topology alphabet sequence` | A unique nonblank ID and positive length (exact integer for cells, real value for points). Full source length. |
| `feature` | `seq_id start end` | `strand feature_id type label segments` | Ordered closed bounds; use segments for a split feature. |
| `site` | `seq_id pos` | `feature_id strand label` | One observed source position. |
| `cut` | `seq_id pos` | `cut_top cut_bottom cut_status` | The anchor is a residue. Cuts are boundaries in 0…L or unknown. |
| `point_link` | `seq_id pos seq_id2 pos2` | `link_id row_id row_id2 instance_id instance_id2` | Each point must exist on its own source. |
| `interval_link` | `seq_id start end seq_id2 start2 end2` | `strand strand2 direction identity_pct alignment_length` | Order each end independently. Identity is a percentage, not a fraction. |
| `point_signal` | `seq_id pos` | `value value_unit` | Map a numerical measurement or choose an explicit statistic. |
| `interval_signal` | `seq_id start end` | `value value_unit` | A window observation, not the count of its residues. |
| `residue` | `seq_id pos letter` | `instance_id` | One nongap symbol per source position; pass `alphabet` as a layer parameter when needed. |
| `grid` | `seq_id pos letter` | `instance_id source_pos strand` | Local grid positions; pass `alphabet` / `gap_chars` / `aligned` as layer parameters when needed. |
| `alignment` | `alignment_id seq_id row_id column pos letter alphabet` | `is_gap strand domain_type source_scope` | Prepared by `as_ggchord_alignment()`; one cell per row and column, with `pos = NA` on gaps. |
| `window` | `instance_id seq_id start end` | `orientation` | One unique display instance per window. |

## Keep identities separate {#identity}

A repeated A–B–A view has two references and three `instance_id` values. A single source may supply several alignment rows; select `row_id` and `row_id2` when necessary. The first endpoint has no suffix and the second uses `2`. A feature spanning the origin of a 1,000-base circle can be recorded in pieces 900–1,000 and 1–100, never as a reversed interval. See [instances](multi-sequence-layout.md), [grids](grid-guide.md) and [track scales](scale-scope.md).

For either link shape, use `row_id` and `row_id2` to select Grid rows, `instance_id` and `instance_id2` for repeated displays, or `panel_path` and `panel_path2` for Fusion panels. Within a Fusion panel, `facet` and `facet2` accept named lists of facet values. These selectors address a display, not a new source.

On a signal table, `value_unit` is a nonempty measurement unit or `NA`, not a track height. On a Grid, `display_col` and `display_row` are reserved for geometry. Gap characters (default `"-"` and `"."`) keep their grid column and receive `pos = NA` when ungapped source coordinates are derived.

Use `data_report()` for input lineage. In a layout export, check `stage_status` before using a layer’s geometry. A position query returns `x` and `y` for the display, not replacements for `seq_id` and `pos`. Inspect `status` and `reason` when a position cannot be resolved.

## Coerce, clean, validate and report external tables {#coercion-workflow}

When your tables arrive with custom column headers (`contig`, `from`, `to`, `pid`), use the `as_ggchord_*()` family (`as_ggchord_seq()`, `as_ggchord_feature()`, `as_ggchord_link()`, `as_ggchord_grid()`) with explicit `columns = c(...)` mappings to standardize them without silently guessing column names. Bundle related tables into one **`ggchord_data()`** object, sanitize labels or coordinates with **`clean_ggchord_data()`**, verify multi-level genome groupings with **`validate_ggchord_hierarchy()`**, and audit the result with **`data_report()`**.

{{example:data-coercion-validation}}
