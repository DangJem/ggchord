Decide whether one input row describes two locations, a local alignment, or a member of a family. Each carries different evidence for drawing a connection.

## Inspect the first BLAST alignment {#alignments}

The first line of the installed BLAST table gives the pair, percentage identity, alignment length, mismatches, gap openings, query bounds, subject bounds, E-value and bit score. The query spans bases 26,298–51,139 on MT108731.1 and the subject spans 7,121–31,959 on MT118296.1. The identity in the third field is 98.612%.

```text
MT108731.1	MT118296.1	98.612	24856	314	25	26298	51139	7121	31959	0.0	43960
```

{{example:installed-blast}}

The printed row contains enough information to draw one interval at each end of a ribbon. Its recorded alignment length is 24,856 columns. Subtracting the two query endpoints and adding one instead gives a span of 24,842 bases. Gaps can make the number of alignment columns differ from the span on either sequence. Keep the quantity your question calls for.

## Separate strand from ordered coordinates {#reverse}

In PAF the five leading fields give the query ID, length, bounds and relative strand. The next four describe the target. The first record below shows the 12 mandatory fields, with its optional tags omitted. Compare the minus sign and raw target bounds with the output.

```text
BVI_023A	19600	1727	11139	-	Cflag_017A	21485	7862	17357	9214	9560	60
```

{{example:reader-reverse-paf}}

The raw target bounds 7,862 and 17,357 convert to 7,863–17,357 inclusive; the minus strand is retained. Pass individual HSPs to a [dot plot](dotplot.md). Block ranges read using [chain](../../man/read_chain.Rd), [MAF](../../man/read_maf.Rd), and [delta](../../man/read_delta.Rd) return a `ggchord_import` collection (`$links`, `$alignments`, `$sequences`, `$report`). The chain and MAF readers require Biopython; the delta reader requires the MUMmer `show-coords` executable. For explicitly paired intervals, [BEDPE](../../man/read_bedpe.Rd) preserves the input pairing.

## Read whole-genome chain, MAF and MUMmer delta alignments {#genome-alignments}

{{example:import-genome-alignments}}

## Inspect group membership before constructing pairs {#members}

One line contains group 1166 followed by its four plant feature IDs. The reader returns one membership row per feature, all from file line 1. To draw pairs you also need feature locations and a rule specifying which members to connect.

```text
1166	AT1G50920	AT1G10300	AT1G80770	AT3G23860
```

{{example:installed-members}}

[Validate and aggregate evidence](evidence-operations.md) · [Connect intervals and points](multi-sequence-links.md)
