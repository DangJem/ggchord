A wide band in a figure could come from one observed alignment. It could also outline a group of smaller matches that lie near one another. To tell the difference, keep track of which original rows contributed to each band. Below we start with five records, apply three small decisions in order, and use the identifiers printed at the end to work backwards from a band to its inputs.

## Validate one observed pair and choose rows {#validate}

All five rows connect A (100 bp) to B (80 bp) on the plus strand. The first two rows are identical. The third follows near them, the fourth is distant, and the fifth has only 75% identity. Validate their identifiers and coordinate bounds before combining them. For raw file fields, [inspect a BLAST record](import-relations.md#alignments).

Read the five observations before choosing any. Compare the first two rows, then predict which row the 90% test will discard.

{{step:evidence-members:observations}}

## Check what went into a summary {#members}

Keep rows with at least 90% identity, remove exact duplicates, then merge collinear intervals separated by at most 2 bp on each reference. Check `n_members`, `is_summary` and `source_members` in the result.

Check the two intermediate counts. Four rows passed the threshold, but one was an exact duplicate. Only three records can contribute intervals to the merge.

{{step:evidence-members:kept}}

Merge those three surviving observations. Read the member IDs in the final column to identify which ones shared a band.

{{example:evidence-members}}

Account for the two missing input rows as well. Row 5 failed the identity threshold; row 2 was a copy of row 1. Neither contributed a new interval to the summary. If the two remaining neighbouring matches have a gap between them, their outer envelope still spans that gap. This matters when choosing what the finished band is claimed to show.

The merged row spans A 10–20 and B 20–30. The distant row spans A 60–65 and B 50–55 and retains its observed status. The source IDs identify rows 1 and 3 in the summary and row 4 in the single observation.

## Choose the right output for the drawing {#draw}

Use the individually observed rows for an [alignment dot plot](dotplot.md). A ribbon can represent a summary, provided its caption says how the interval was formed. [Binning nearby links](../../man/bundle_ggchord_links.Rd) groups them in reference bins; record the bin count and the minimum number of members. When a colour represents identity, decide explicitly which measured or summarized quantity the colour encodes.

## Link orthology clusters, segment bundles and focus tracks {#clusters-and-focus}

Four high-level operations extend evidence preparation across multi-genome workflows:

- **`filter_ggchord_links()`**, **`deduplicate_ggchord_links()`**, and **`merge_ggchord_links()`** clean and consolidate raw BLAST/PAF tables while recording `n_members` and `source_members`.
- **`link_ggchord_clusters()`** connects features belonging to shared orthology clusters across explicitly chosen sequence `pairs`.
- **`segment_ggchord_data()`** and **`focus_ggchord_track()`** crop an entire `ggchord_data()` bundle or quantitative signal table onto named biological `loci` (each with a `locus_id`) without fabricating new sequence lengths.

{{example:evidence-clusters-segment}}

[Inspect the original endpoints](import-relations.md) · [Follow a named layer into its output](diagnostics.md)
