A drawing can show each local alignment, or one band summarising several alignments. Keep the original records and give the derived table a separate name. This makes both displays reproducible from one file.

## Validate one observed pair and choose rows {#validate}

The installed BLAST table contains seven HSPs for one ordered pair of phages. The [drawing guide](multi-sequence-links.md) uses three of those HSPs from a preselected teaching dataset. Here, start with the seven file records and validate their link columns and reference bounds. With `action = "report"`, inspect `valid` and the `issues` table. If a reference ID is missing or an endpoint is out of range, compare the source line with the full reference dictionary.

## Check what went into a summary {#members}

Select alignments with at least 90% identity, order them by decreasing alignment length, remove exact duplicates, then merge compatible intervals within a 500 bp gap. Read `n_members` and `is_summary` together with the original row IDs.

{{example:evidence-members}}

The first merged span covers query bases 21,513–51,139. Its two members were the second and first file records. A row with just one member retains its observed status. For multiple input files, inspect `source_member_locations` in the lineage report to distinguish files that each have a line 1. The change history documents each operation; the lineage report follows the rows in the current result.

## Choose the right output for the drawing {#draw}

Use the individually observed rows for an [alignment dot plot](dotplot.md). A ribbon can represent a summary, provided its caption says how the interval was formed. [Binning nearby links](../../man/bundle_ggchord_links.Rd) groups them in reference bins; record the bin count and the minimum number of members. When a colour represents identity, decide explicitly which measured or summarized quantity the colour encodes.

[Inspect the original endpoints](import-relations.md) · [Follow a named layer into its output](diagnostics.md)
