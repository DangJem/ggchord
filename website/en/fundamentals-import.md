In the quick-start page you typed sequence lengths and match bounds by hand. Real projects start from files on disk: FASTA sequences, GFF3 or GenBank annotations, BLAST or PAF alignments, and bedGraph or BigWig quantitative signals. This lesson shows how `ggchord` reads those files directly into **canonical typed tables** so your plotting code stays short, explicit, and free of repetitive column boilerplate.

## Read files with dedicated readers {#readers}

`ggchord` provides one focused reader per standard bioinformatics format. Every reader validates coordinates, converts reversed BLAST/PAF intervals into ascending 1-based closed bounds (`start <= end`, `start2 <= end2`) while storing biological direction in `strand` and `strand2`, and returns a typed data frame tagged with its canonical role:

| Bioinformatics input | Reader function | Canonical class | Key columns carried automatically |
| --- | --- | --- | --- |
| Reference lengths / FASTA | `read_fasta_lengths(file, seq_unit = "bp")` | `ggchord_seq_df` | `seq_id`, `length`, `seq_unit`, `topology` |
| Gene / feature annotations | `read_gff3()` / `read_genbank()` / `read_bed()` | `ggchord_feature_df` | `seq_id`, `start`, `end`, `strand`, `feature_id` |
| Pairwise alignments | `read_blast()` / `read_paf()` / `read_delta()` | `ggchord_link_df` | `seq_id`, `start`, `end`, `seq_id2`, `start2`, `end2`, `strand`, `strand2` |
| Quantitative signals | `read_bedgraph()` / `read_bigwig()` | `ggchord_signal_df` | `seq_id`, `start`, `end`, `value` |
| Multiple alignments | `read_aligned_fasta(file, alphabet = "DNA")` | `ggchord_alignment` | Passes directly into `ggchord(aln)` |

When a table comes from a `read_*()` reader, an `as_ggchord_*()` preparer, or a `ggchord` data operation such as `filter_ggchord_links()`, layers recognise its structural coordinates automatically (and standard `dplyr::filter()` / `mutate()` preserve the canonical class; if you combine multiple files with `bind_rows()` or `left_join()`, wrap the combined result once with `as_ggchord_*()` or map structural roles explicitly). You only map **visual aesthetics** such as `aes(fill = identity_pct)` or `aes(label = seq_id)`.

## Plot real GFF3 and BLAST files end to end {#real-example}

The example below uses two bundled bacteriophage files shipped inside `ggchord`: a Prodigal GFF3 annotation file for `MT108731.1` and a 12-column BLAST outfmt6 table comparing `MT108731.1` against `MT118296.1`. Notice how `geom_gene(data = genes)` and `geom_link_ribbon(aes(fill = identity_pct), data = hits)` require no structural boilerplate once prepared by `read_gff3()` and `read_blast()`.

{{example:fundamentals-real-files}}

Inspect how cleanly each responsibility stays separate: `read_gff3()` extracts coding intervals, `read_blast()` normalises reverse-strand subjects, `filter_ggchord_links()` screens for alignments at least 800 bp long with `>= 85%` identity, and `ggchord()` projects all three tables together without merging them into one giant frame.

## Working with plain data frames {#plain-frames}

If you already hold an ordinary `data.frame` or tibble from another R package, you have two equally clean options:

1. **Wrap it once with a preparer** (`as_ggchord_seq()`, `as_ggchord_feature()`, `as_ggchord_link()`), which validates units and tags the canonical class so downstream layers stay concise.
2. **Map structural roles explicitly** inside `aes()` — either by named roles (`aes(seq_id = chrom, length = bp)`) or using `ggchord::aes()` positional shorthand (`ggchord(df, aes(chrom, bp))`). `ggchord` never silently guesses columns on an untyped `data.frame`, preventing subtle bugs when a table contains unrelated `start` or `x` columns.

> **Further reading in Data and operations:** See [Read sequences and annotations](import-sequences.md), [Read alignments and relationships](import-relations.md), and [Standard data tables](standard-tables.md).

Next: control sequence order, flips, display windows, and clade groups with `layout_sequences()` in [Sequence order, orientation, windows and groups](fundamentals-layout.md).
