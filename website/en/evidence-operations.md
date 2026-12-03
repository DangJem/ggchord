A drawing can show individual alignments or a band summarising several. Keep the five teaching rows below alongside the derived table so you can identify the inputs that formed each band.

## Validate one observed pair and choose rows {#validate}

All five rows connect A (100 bp) to B (80 bp) on the plus strand. The first two rows are identical. The third follows near them, the fourth is distant, and the fifth has only 75% identity. Validate their identifiers and coordinate bounds before combining them. For raw file fields, [inspect a BLAST record](import-relations.md#alignments).

## Check what went into a summary {#members}

Keep rows with at least 90% identity, remove exact duplicates, then merge collinear intervals separated by at most 2 bp on each reference. Check `n_members`, `is_summary` and `source_members` in the result.

{{example:evidence-members}}

The merged row spans A 10–20 and B 20–30. The distant row spans A 60–65 and B 50–55 and retains its observed status. The source IDs identify rows 1 and 3 in the summary and row 4 in the single observation.

## Choose the right output for the drawing {#draw}

Use the individually observed rows for an [alignment dot plot](dotplot.md). A ribbon can represent a summary, provided its caption says how the interval was formed. [Binning nearby links](../../man/bundle_ggchord_links.Rd) groups them in reference bins; record the bin count and the minimum number of members. When a colour represents identity, decide explicitly which measured or summarized quantity the colour encodes.

[Inspect the original endpoints](import-relations.md) · [Follow a named layer into its output](diagnostics.md)
